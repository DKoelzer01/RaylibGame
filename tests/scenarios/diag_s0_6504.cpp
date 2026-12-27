// (#6504) DIAG, never merged: S0 after a mine under real generated water breaks open. RAYLIBGAME_6504_SITES: comma list of
// deep,shallow,river,coast (default deep,shallow). RAYLIBGAME_6504_CASES: of control,roof1,mine (default roof1,mine).
#include "scenario.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0spot.h"
#include "s0snapshot.h"
#include "s0world.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "worldtypes.h"
#include "weather.h"
#include "world.h"
#include "rivers.h"
#include "swe_tier.h"
#include "raymath.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <thread>
#include <vector>

namespace {

double gStart = 0.0; // wall-clock: the sandbox's limit

struct Pick {
    std::string kind, what;
    Vector3 dir{};
};

std::string Env(const char* n, const char* d) { const char* v = std::getenv(n); return v && *v ? v : d; }

Vector3 Offset(Vector3 d, float ex, float ny, float R) {
    const s0world::Anchor a = s0world::AnchorAt(Vector3Scale(d, R), R);
    return Vector3Normalize(Vector3Add(Vector3Scale(d, R), Vector3Add(Vector3Scale(a.east, ex), Vector3Scale(a.north, ny))));
}

bool PickLake(const PlanetField& f, float lo, float hi, Pick& out) {
    const RiverNetwork* net = f.rivers();
    for (int id = 0; id < net->lakeCount(); ++id) {
        const RiverNetwork::LakeInfo& L = net->lakeInfo(id);
        if (L.r < 20.0f || L.r > 90.0f || L.level < 3.0f || L.depth < lo) continue;
        const float step = std::max(3.0f, L.r / 12.0f);
        float best = 0.0f;
        Vector3 at{};
        for (float y = -L.r; y <= L.r; y += step)
            for (float x = -L.r; x <= L.r; x += step) {
                const Vector3 d = Offset(L.dir, x, y, f.radius);
                float level = 0, outside = 1;
                int got = -1;
                if (!net->lakeAt(d, level, outside, got) || got != id || outside > 0.0f) continue;
                const float depth = level - f.elevation(d, 0.0f);
                if (depth > best) best = depth, at = d;
            }
        if (best < lo || best > hi) continue;
        out.dir = at;
        char s[160];
        std::snprintf(s, sizeof s, "lake %d r %.0f level %.2f bakeDepth %.1f; groundDepth at site %.2f", id, L.r, L.level, L.depth, best);
        out.what = s;
        return true;
    }
    return false;
}

bool PickRiver(const PlanetField& f, Pick& out) {
    bool found = false;
    f.rivers()->forEachCentrePoint(20.0f, [&](Vector3 d, float level, float depth) {
        if (found || depth < 2.0f || depth > 8.0f || level < 8.0f) return;
        float l = 0;
        if (f.rivers()->lakeAt(d, l)) return;
        const float g = level - f.elevation(d, 0.0f);
        if (g < 1.5f || g > 8.0f) return;
        out.dir = d;
        char s[120];
        std::snprintf(s, sizeof s, "river level %.2f channel depth %.1f; groundDepth %.2f", level, depth, g);
        out.what = s;
        found = true;
    });
    return found;
}

bool PickCoast(const PlanetField& f, Pick& out) {
    const int n = 400000;
    for (int k = 0; k < n; ++k) {
        const float y = 1.0f - 2.0f * (k + 0.5f) / n, r = std::sqrt(1.0f - y * y), a = 2.39996323f * k;
        const Vector3 d{ r * std::cos(a), y, r * std::sin(a) };
        const float e = f.elevation(d, 0.0f);
        if (e > -5.0f || e < -14.0f) continue;
        float l = 0;
        if (f.rivers()->lakeAt(d, l)) continue;
        for (int q = 0; q < 8; ++q) {
            if (f.elevation(Offset(d, 40.0f * std::cos(q * 0.785398f), 40.0f * std::sin(q * 0.785398f), f.radius), 0.0f) < 1.0f) continue;
            out.dir = d;
            char s[80];
            std::snprintf(s, sizeof s, "coast, sea depth %.2f, land within 40 m", -e);
            out.what = s;
            return true;
        }
    }
    return false;
}

void Carve(Planetoid& a, s0world::World& w, Vector3 at, float radius) {
    TerrainDeltasBuilder b(a.edits ? *a.edits : TerrainDeltas{});
    TerrainEdit e{ at, radius, 0.0f };
    e.carve = true;
    b.apply(e, *a.field);
    a.edits = b.finish();
    w.TerrainEdited(a, at, radius);
}

struct Run {
    s0world::World w{ s0world::PlanetMaker() };
    Planetoid a;
    const PlanetField& f;
    Vector3 player{};
    s0source::Region reg{};
    int kI = 0, kJ = 0, W = 0, tick = 0;
    double floorM = 0.0, level = 0.0, holeBed0 = 0.0, wet0 = 0.0;
    double stepS = 0.0, measureS = 0.0;
    std::vector<double> surf0; // by window column; -1e9: dry at the start
    double peak = -1e9, peakNear = -1e9, peakDepth = 0.0;
    int peakAt = 0, first1 = -1, last1 = -1, n1max = 0;
    // the drawn surface (s0surface: solver floor + simulated water; counted water only deepens it downwards)
    double vis = -1e9, visNow = -1e9;
    int visAt = 0, visFirst = -1, visLast = -1;
    std::string visInfo;
    std::string peakInfo, tag;

    Run(ScenarioCtx& c, const PlanetField& field, const Pick& p)
        : a("d6504", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, c.body->seed, field.radius), f(field) {
        a.field = std::shared_ptr<PlanetField>(std::shared_ptr<PlanetField>(), const_cast<PlanetField*>(&field));
        player = Vector3Scale(p.dir, f.radius + std::max(f.elevation(p.dir, 0.0f), 0.0f) + 20.0f);
        if (std::getenv("RAYLIBGAME_6504_GAMEVIEW")) { // the look scenario's camera: 80 m off on the lowest side, 110 m up
            const float level = f.elevation(p.dir, 0.0f) + 12.19f;
            Vector3 side = p.dir;
            float low = 1e9f;
            for (int q = 0; q < 16; ++q) {
                const Vector3 d = Offset(p.dir, 80.0f * std::cos(q * 0.3926991f), 80.0f * std::sin(q * 0.3926991f), f.radius);
                float h = 0.0f;
                for (int k = 1; k <= 4; ++k) h = std::max(h, f.elevation(Vector3Normalize(Vector3Lerp(p.dir, d, k * 0.25f)), 0.0f));
                if (h < low) low = h, side = d;
            }
            player = Vector3Scale(side, f.radius + std::max(level, low) + 110.0f);
            printf("D6504 gameview: player %.0f m from the site\n", f.radius * std::acos(std::clamp(Vector3DotProduct(p.dir, side), -1.0f, 1.0f)));
        }
    }
    // the game's own picture: snapshot surfM (clipped cells, the solver floor, raised floors in) over max(level, start)
    std::vector<double> clip0;
    std::vector<int64_t> bed0;
    s0world::World* cur = &w; // the loaded world after a mid-event save
    std::unique_ptr<s0world::World> w2;
    void reload(int t) {
        cur->ForSave([](uint64_t, s0sites::Site&) {});
        s0world::Saved sv;
        cur->Save(sv);
        const long long was = (long long)cur->site()->totalUm();
        auto nw = std::make_unique<s0world::World>(s0world::PlanetMaker());
        nw->Restore(std::move(sv));
        for (int n = 0; n < 200000 && !nw->view().now; ++n) { nw->Step(a, player, 0.0); nw->Wait(); }
        w2 = std::move(nw);
        cur = w2.get();
        printf("D6504K SAVE %s +%d: total before %.1f m^3, loaded %.1f m^3\n", tag.c_str(), t, was * 1e-6, (long long)cur->site()->totalUm() * 1e-6);
        clip(t, true);
    }
    double clipBefore = -1e9, clipAfter = -1e9, rawMax = -1e9, clipEnd = -1e9;
    int clipLast1 = -1, clipCols1 = 0;
    bool clipZ(int q, double& z) const {
        const s0snap::Snapshot* n = cur->view().now;
        const s0snap::Column& col = n->col[(size_t)q];
        if (!(col.depthM > 0.3f) || std::isnan(col.surfM)) return false;
        z = floorM + col.surfM;
        return true;
    }
    void clipBase() {
        clip0.assign((size_t)W * W, -1e9);
        for (int q = 0; q < W * W; ++q) { double z; if (clipZ(q, z)) clip0[(size_t)q] = z; }
        bed0.assign((size_t)W * W, 0);
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) bed0[(size_t)y * W + x] = cur->site()->window()->bedUm(x, y);
    }
    void floors(int t) {
        const s0sites::Site& s = *cur->site();
        const swe::Hybrid& h = *s.window();
        int cols = 0, up = 0;
        double sum = 0, top = 0, rise = 0;
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                const double c = s.countedUm(s.originX() + x, s.originY() + y) * 1e-6;
                if (c > 0) ++cols, sum += c, top = std::max(top, c);
                const double r = (h.bedUm(x, y) - bed0[(size_t)y * W + x]) * 1e-6;
                if (r > 0.5) ++up, rise = std::max(rise, r);
            }
        printf("D6504K FLOOR %s +%d: counted cols %d sum %.1f m^3 most %.2f m; floor up >0.5 m in %d cols, most %.2f m\n", tag.c_str(), t, cols, sum, top, up, rise);
    }
    void clip(int t, bool force = false) { // t: ticks since the dig
        const swe::Hybrid& h = *cur->site()->window();
        double best = -1e9, raw = -1e9;
        int n1 = 0, ax = -1, ay = -1;
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                const size_t q = (size_t)y * W + x;
                double z;
                if (clipZ((int)q, z)) {
                    const double ex = z - std::max(level, clip0[q]);
                    if (ex > best) best = ex, ax = x, ay = y;
                    if (ex > 1.0) ++n1;
                }
                const double sim = h.columnWaterUm(x, y) * 1e-6;
                if (sim > 0.3) raw = std::max(raw, floorM + h.bedUm(x, y) * 1e-6 + sim - std::max(level, clip0[q]));
            }
        if (ax >= 0 && t % 200 == 0) {
            const s0sites::Site& site = *cur->site();
            const size_t q = (size_t)ay * W + ax;
            const Vector3 d = s0source::ColumnDir(reg, site.originX() + ax, site.originY() + ay, f.radius);
            float lake = -9999, outside = 1; int id = -1;
            const bool in = f.rivers() && f.rivers()->lakeAt(d, lake, outside, id);
            const double sim = h.columnWaterUm(ax, ay) * 1e-6, bed = floorM + h.bedUm(ax, ay) * 1e-6;
            double z = 0;
            clipZ((int)q, z);
            printf("D6504COL +%d column (%d, %d) from mine (%d, %d): over %.2f | ground (natural) %.2f, solver bed %.2f | water top %.2f (bed + sim %.2f) sim %.3f counted %.3f | lake here %.2f (lakeAt %d id %d outside %.2f) | dug column's level %.2f, this column's surface at dig %.2f, at start bed %.2f | boxAt %d\n",
                   t, ax, ay, site.originX() + ax - kI, site.originY() + ay - kJ, best, f.elevation(d, 0.0f), bed, z, bed + sim, sim,
                   site.countedUm(site.originX() + ax, site.originY() + ay) * 1e-6, lake, (int)in, id, outside, level, clip0[q], floorM + bed0[q] * 1e-6, h.boxAt(ax, ay));
            fflush(stdout);
        }
        (t <= 200 ? clipBefore : clipAfter) = std::max(t <= 200 ? clipBefore : clipAfter, best);
        rawMax = std::max(rawMax, raw);
        clipEnd = best;
        if (best > 1.0) clipLast1 = t;
        if (t > 200) clipCols1 = std::max(clipCols1, n1);
        if (force || t % 400 == 0 || t == 20 || t == 80 || t == 200) floors(t);
        if (force || t % 200 == 0 || t == 20 || t == 80)
            printf("D6504K %s +%d clipped %.2f cols>1m %d raw %.2f massErr %lld\n", tag.c_str(), t, best, n1, raw, (long long)cur->site()->massErrorUm()), fflush(stdout);
    }
    void step() {
        const double t0 = GetTime(); // wall-clock: a metric
        cur->Step(a, player, 0.025);
        cur->Wait();
        stepS += GetTime() - t0; // wall-clock: a metric
        ++tick;
    }
    bool start(const Pick& p) {
        for (int n = 0; n < 200000 && !w.view().now; ++n) {
            w.Step(a, player, 0.0);
            w.Wait();
            std::this_thread::sleep_for(std::chrono::milliseconds(2));
        }
        if (!w.view().now) return false;
        reg = s0source::FitRegion(f, w.view().anchor.up, s0world::kPlanetRegion, s0world::kPlanetRegion);
        if (!s0source::ColumnOf(reg, p.dir, f.radius, kI, kJ)) return false;
        floorM = (double)w.view().floorRadius - f.radius;
        W = w.view().window;
        for (int n = 0; n < 40; ++n) step();
        return true;
    }
    // metres above sea level of the column's water surface (bed + water, rock between runs not counted); false: under 0.3 m
    bool surface(int i, int j, double& s, double& depth) const {
        int64_t um = 0, bed = 0;
        if (!cur->site()->columnWater(i, j, um, bed)) return false;
        depth = um * 1e-6;
        s = floorM + (bed + um) * 1e-6;
        return depth > 0.3;
    }
    // drawn surface of window column (x, y), m above sea level; false: under 0.3 m of water
    bool drawn(int x, int y, double& z) const {
        const swe::Hybrid& h = *cur->site()->window();
        const double sim = h.columnWaterUm(x, y) * 1e-6, cnt = cur->site()->countedUm(cur->site()->originX() + x, cur->site()->originY() + y) * 1e-6;
        if (sim > 1.0) { // thinner: a film running down a slope
            z = floorM + h.bedUm(x, y) * 1e-6 + sim;
            return true;
        }
        int64_t um = 0, bed = 0;
        cur->site()->columnWater(cur->site()->originX() + x, cur->site()->originY() + y, um, bed);
        z = floorM + bed * 1e-6 + cnt;
        return cnt > 1.0;
    }
    void baseline() {
        const int ox = cur->site()->originX(), oy = cur->site()->originY();
        surf0.assign((size_t)W * W, -1e9);
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                double s, d;
                if (surface(ox + x, oy + y, s, d)) surf0[(size_t)y * W + x] = s;
            }
        int64_t um = 0, bed = 0;
        cur->site()->columnWater(kI, kJ, um, bed);
        holeBed0 = floorM + bed * 1e-6;
        level = floorM + (bed + um) * 1e-6;
    }
    std::string column(int i, int j) const {
        const s0sites::Site& s = *cur->site();
        const swe::Hybrid& h = *s.window();
        const int x = i - s.originX(), y = j - s.originY();
        if (x < 1 || y < 1 || x >= W - 1 || y >= W - 1) return "outside window";
        int64_t um = 0, bed = 0;
        s.columnWater(i, j, um, bed);
        const swe::ColumnProbe p = h.probe(x, y);
        char b[600];
        std::snprintf(b, sizeof b,
                      "(%d,%d) from mine: solver floor %.2f true bed %.2f water(depth figure = simulated+counted) %.2f = sim %.2f + counted %.2f; probe run-from-bed %.2f hidden %d; boxAt %d; lid %.2f; surf %.2f; nbr water %.2f %.2f %.2f %.2f; spans",
                      i - kI, j - kJ, floorM + h.bedUm(x, y) * 1e-6, floorM + bed * 1e-6, um * 1e-6, h.columnWaterUm(x, y) * 1e-6, s.countedUm(i, j) * 1e-6, p.depthUm * 1e-6,
                      (int)p.hidden, h.boxAt(x, y), h.g.lidUm(x, y) == swe::kNoLidUm ? 9999.0 : floorM + h.g.lidUm(x, y) * 1e-6,
                      floorM + h.bedUm(x, y) * 1e-6 + h.columnWaterUm(x, y) * 1e-6, s.waterUm(i - 1, j) * 1e-6, s.waterUm(i + 1, j) * 1e-6, s.waterUm(i, j - 1) * 1e-6,
                      s.waterUm(i, j + 1) * 1e-6);
        std::string out = b;
        for (const swe::SolidSpan& q : h.terrain().spans(x, y)) {
            std::snprintf(b, sizeof b, " [%.2f %.2f]", floorM + q.z0Um * 1e-6, floorM + q.z1Um * 1e-6);
            out += b;
        }
        return out;
    }
    void measure(bool print) {
        const double m0 = GetTime(); // wall-clock: a metric
        const s0sites::Site& s = *cur->site();
        const int ox = s.originX(), oy = s.originY();
        double best = -1e9, near = -1e9, deep = 0.0;
        int bi = kI, bj = kJ, n1 = 0;
        for (int y = 0; y < W; ++y)
            for (int x = 0; x < W; ++x) {
                double sf, d;
                if (!surface(ox + x, oy + y, sf, d)) continue;
                const double ex = sf - std::max(level, surf0[(size_t)y * W + x]);
                if (ex > best) best = ex, bi = ox + x, bj = oy + y, deep = d;
                if (std::max(std::abs(ox + x - kI), std::abs(oy + y - kJ)) <= 8) near = std::max(near, ex);
                if (ex > 1.0) ++n1;
            }
        {
            double v = -1e9;
            int vi = kI, vj = kJ;
            for (int y = 0; y < W; ++y)
                for (int x = 0; x < W; ++x) {
                    double z;
                    if (!drawn(x, y, z)) continue;
                    const double ex = z - std::max(level, surf0[(size_t)y * W + x]);
                    if (ex > v) v = ex, vi = ox + x, vj = oy + y;
                }
            visNow = v;
            if (v > 1.0) {
                if (visFirst < 0) visFirst = tick;
                visLast = tick;
            }
            if (v > vis) vis = v, visAt = tick, visInfo = column(vi, vj);
            if (print) printf("D6504 %s t %d DRAWN excess max %.2f at %s\n", tag.c_str(), tick, v, column(vi, vj).c_str());
        }
        measureS += GetTime() - m0; // wall-clock: a metric
        if (print) {
            // m3 over the window (1 m2 columns): simulated, counted, the counted part that sits under a floor over the true bed,
            // and what stands above the level where the floor was raised
            double sim = 0, cnt = 0, over = 0, above = 0;
            int nCnt = 0, nRaised = 0, nAbove = 0;
            const swe::Hybrid& h = *s.window();
            for (int y = 0; y < W; ++y)
                for (int x = 0; x < W; ++x) {
                    const double c = s.countedUm(ox + x, oy + y) * 1e-6, v = h.columnWaterUm(x, y) * 1e-6;
                    sim += v;
                    cnt += c;
                    if (c > 0) ++nCnt;
                    int64_t um = 0, bed = 0;
                    s.columnWater(ox + x, oy + y, um, bed);
                    const double fl = floorM + h.bedUm(x, y) * 1e-6, tb = floorM + bed * 1e-6;
                    if (c > 0 && fl > tb + 0.01) over += std::min(c, fl - tb), ++nRaised;
                    const double ex = tb + um * 1e-6 - std::max(level, surf0[(size_t)y * W + x]);
                    if (um > 300000 && ex > 1.0) above += std::min(um * 1e-6, ex), ++nAbove;
                }
            printf("D6504 %s t %d sums: sim %.1f counted %.1f (in %d cols; under a raised floor %.1f in %d) sim+counted %.1f; above level+1m: %.1f m3 in %d cols; wall step %.0f s measure %.0f s\n",
                   tag.c_str(), tick, sim, cnt, nCnt, over, nRaised, sim + cnt, above, nAbove, stepS, measureS);
        }
        if (best > 1.0) {
            if (first1 < 0) first1 = tick;
            last1 = tick;
        }
        n1max = std::max(n1max, n1);
        if (best > peak) peak = best, peakAt = tick, peakDepth = deep, peakInfo = column(bi, bj);
        peakNear = std::max(peakNear, near);
        if (!print) return;
        const s0sites::Ledger l = s.ledger();
        printf("D6504 %s t %d: excess max %.2f (near hole %.2f) cols>1m %d; gen %.1f src %.1f sunk %.1f left %.1f evap %.1f edits %.1f total %.1f massErr %lld rebuilds %d [m3]\n",
               tag.c_str(), tick, best, near, n1, l.generated * 1e-6, l.sourced * 1e-6, l.sunk * 1e-6, l.leftEdges * 1e-6, l.evaporated * 1e-6,
               l.edits * 1e-6, s.totalUm() * 1e-6, (long long)s.massErrorUm(), s.rebuilds());
        printf("D6504 %s t %d hole column %s\n", tag.c_str(), tick, column(kI, kJ).c_str());
        if (best > 1.0) printf("D6504 %s t %d tallest column %s\n", tag.c_str(), tick, column(bi, bj).c_str());
        fflush(stdout);
    }
};

void Case(ScenarioCtx& c, const PlanetField& f, const Pick& p, const std::string& cs) {
    const double t0 = GetTime(); // wall-clock: a metric
    auto r = std::make_unique<Run>(c, f, p);
    r->tag = p.kind + "/" + cs + "/seed" + std::to_string(c.body->seed);
    const char* tag = r->tag.c_str();
    if (!c.check(r->tag + ": window", r->start(p))) return;
    r->baseline();
    const double bed = r->holeBed0;
    float shiftE = 0, shiftN = 0;
    std::sscanf(Env("RAYLIBGAME_6504_SHIFT", "0,0").c_str(), "%f,%f", &shiftE, &shiftN);
    auto at = [&](float depth, float ex) {
        const Vector3 d = Offset(s0source::ColumnDir(r->reg, r->kI, r->kJ, f.radius), ex + shiftE, shiftN, f.radius);
        return Vector3Scale(d, f.radius + (float)bed - depth);
    };
    printf("D6504 %s start: %s; player elev ground %.2f; floor %.2f layers %d (box top %.2f); window %d; site col bed %.2f level %.2f depth %.2f\n", tag,
           p.what.c_str(), f.elevation(p.dir, 0.0f), r->floorM, r->reg.layers, r->floorM + r->reg.layers, r->W, bed, r->level, r->level - bed);
    r->measure(true);
    if (cs == "mine")
        for (float ex : { 0.0f, 4.0f, 8.0f }) Carve(r->a, r->w, at(2.0f + 3.0f, ex), 3.0f);
    for (int n = 0; n < 200 || (n < 800 && r->w.waitingBlocks() > 0); ++n) {
        r->step();
        if (n % 10 == 0) r->measure(false);
    }
    r->measure(true);
    printf("D6504 %s pre-dig peak excess %.2f\n", tag, r->peak);
    r->peak = r->peakNear = -1e9;
    r->first1 = r->last1 = -1;
    r->n1max = 0;
    r->vis = -1e9;
    r->visFirst = r->visLast = -1;
    const int digTick = r->tick;
    r->clipBase();
    if (cs == "roof1") Carve(r->a, r->w, at(1.0f + 2.5f, 0.0f), 2.5f); // #6504's case
    if (cs == "mine") Carve(r->a, r->w, at(1.0f, 0.0f), 2.0f);         // the roof broken open
    const int marks[] = { 1, 10, 50, 200, 500, 1000, 2000, 3000, 4000 };
    int m = 0;
    const int ticks = std::atoi(Env("RAYLIBGAME_6504_TICKS", "4000").c_str());
    const double budget = std::atof(Env("RAYLIBGAME_6504_WALL", "700").c_str());
    int t = 1;
    for (; t <= ticks; ++t) {
        r->step();
        r->clip(t);
        if (t == std::atoi(Env("RAYLIBGAME_6504_SAVE", "0").c_str())) r->reload(t);
        const bool mark = m < 9 && t == marks[m];
        if (mark) ++m;
        const bool out = GetTime() - gStart > budget; // wall-clock: the sandbox kills a command at 900 s
        if (mark || out || t % 20 == 0 || t < 100 && t % 5 == 0) r->measure(mark || out);
        if (out) break;
    }
    t = std::min(t, ticks);
    printf("D6504K RESULT %s: ticks %d; clipped max first 5 s %.2f, after 5 s %.2f (cols>1m at most %d), last tick over 1 m +%d, end %.2f; raw max %.2f; massErr %lld\n",
           tag, t, r->clipBefore, r->clipAfter, r->clipCols1, r->clipLast1, r->clipEnd, r->rawMax, (long long)r->cur->site()->massErrorUm());
    r->floors(t);
    printf("D6504 RESULT %s: peak excess over level %.2f m at tick +%d (column depth %.2f), near hole %.2f; >1m from +%d to +%d of %d run; max cols >1m %d; wall %.0f s\n",
           tag, r->peak, r->peakAt - digTick, r->peakDepth, r->peakNear, r->first1 < 0 ? -1 : r->first1 - digTick,
           r->last1 < 0 ? -1 : r->last1 - digTick, t, r->n1max, GetTime() - t0); // wall-clock: a metric
    printf("D6504 %s peak column %s\n", tag, r->peakInfo.c_str());
    printf("D6504 RESULT-DRAWN %s: drawn surface peak %.2f m over level at +%d; >1m from +%d to +%d; at the end %.2f\n", tag, r->vis, r->visAt - digTick,
           r->visFirst < 0 ? -1 : r->visFirst - digTick, r->visLast < 0 ? -1 : r->visLast - digTick, r->visNow);
    printf("D6504 %s drawn peak column %s\n", tag, r->visInfo.c_str());
    fflush(stdout);
}

} // namespace

SCENARIO("diag/s0-6504") {
    s.tags = { "diag6504" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3000.0;
    s.record = false;
    s.step("run", 2900.0, [](ScenarioCtx& c) {
        gStart = GetTime(); // wall-clock: the sandbox's limit
        const PlanetField& f = *c.field;
        const std::string sites = Env("RAYLIBGAME_6504_SITES", "deep,shallow"), cases = Env("RAYLIBGAME_6504_CASES", "roof1,mine");
        for (const std::string kind : { "deep", "shallow", "river", "coast" }) {
            if (sites.find(kind) == std::string::npos) continue;
            Pick p;
            p.kind = kind;
            const bool ok = kind == "deep"      ? PickLake(f, 10.0f, 30.0f, p)
                            : kind == "shallow" ? PickLake(f, 2.0f, 4.5f, p)
                            : kind == "river"   ? PickRiver(f, p)
                                                : PickCoast(f, p);
            if (!c.check(kind + ": a site", ok)) continue;
            for (const std::string cs : { "control", "sealed", "roof1", "mine" })
                if (cases.find(cs) != std::string::npos) Case(c, f, p, cs);
        }
        return true;
    });
}

// pictures of the deep lake's case in the real game
namespace {

Pick gLook;
double gLookStart = 0.0;

void Frame6504(ScenarioCtx& c, float back, float up) {
    const PlanetField& f = *c.field;
    const float g = f.elevation(gLook.dir, 0.0f), level = g + 12.19f;
    // the side with the lowest ground, the eye over it
    Vector3 side = gLook.dir;
    float low = 1e9f;
    for (int q = 0; q < 16; ++q) {
        const Vector3 d = Offset(gLook.dir, back * std::cos(q * 0.3926991f), back * std::sin(q * 0.3926991f), f.radius);
        float h = 0.0f;
        for (int k = 1; k <= 4; ++k) {
            const Vector3 m = Vector3Normalize(Vector3Lerp(gLook.dir, d, k * 0.25f));
            h = std::max(h, f.elevation(m, 0.0f));
        }
        if (h < low) low = h, side = d;
    }
    c.camera(Vector3Scale(side, f.radius + std::max(level, low) + up), Vector3Scale(gLook.dir, f.radius + level + 15.0f), side);
    const Vector3 ahead = Vector3Normalize(Vector3Subtract(gLook.dir, side));
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(side, 0.7f), Vector3Scale(ahead, -0.5f))));
    Weather_Force((int)WeatherKind::Clear);
}

void Shot6504(ScenarioDef& s, const char* name, float back, float up, double wait) {
    s.step(name, 900.0, [name, back, up, wait](ScenarioCtx& c) {
        if (c.frame < 2 || gLookStart < 0) gLookStart = c.t;
        Frame6504(c, back, up);
        c.waitingFor("the view");
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || c.t - gLookStart < wait || !WorldIdle()) return false;
        const float R = c.field->radius, g = c.field->elevation(gLook.dir, 0.0f);
        s0spot::Sample q;
        const float floorM = w->view().floorRadius - R;
        for (float z = 100.0f; z > -12.0f; z -= 1.0f)
            if (s0world::Query(*c.body, Vector3Scale(gLook.dir, R + g + z), q) && q.underwater) {
                c.note(TextFormat("D6504LOOK %s: water at the hole up to %.1f m over the old bed; surface %.2f", name, z, floorM + q.surfM));
                break;
            }
        s0world::Wait();
        if (const s0sites::Site* site = w->site(); site && site->window()) {
            const swe::Hybrid& h = *site->window();
            const int W = w->view().window;
            const double level = g + 12.19;
            double best = -1e9, depth = 0.0, at = 0.0;
            int n = 0;
            for (int y = 0; y < W; ++y)
                for (int x = 0; x < W; ++x) {
                    const double sim = h.columnWaterUm(x, y) * 1e-6, ex = floorM + h.bedUm(x, y) * 1e-6 + sim - level;
                    if (sim <= 1.0) continue;
                    if (ex > 1.0) ++n;
                    if (ex > best) best = ex, depth = sim, at = floorM + h.bedUm(x, y) * 1e-6;
                }
            c.note(TextFormat("D6504LOOK %s: window drawn excess max %.2f m (sim %.2f on floor %.2f), cols>1m %d, level %.2f, ledger total %.0f m3 rebuilds %d",
                              name, best, depth, at, n, level, site->totalUm() * 1e-6, site->rebuilds()));
        }
        c.shot(name, 100.0);
        Image img = LoadImageFromScreen();
        ExportImage(img, TextFormat("diag6504_%s.png", name));
        UnloadImage(img);
        gLookStart = -1;
        return true;
    });
}

} // namespace

SCENARIO("diag/s0-6504-look") {
    s.tags = { "diag6504look" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 2800.0;
    s.needsRender = true;
    s.record = false;
    s.step("site", 100.0, [](ScenarioCtx& c) {
        gLookStart = -1;
        return c.check("a site", PickLake(*c.field, 10.0f, 30.0f, gLook), gLook.what);
    });
    Shot6504(s, "before", 80.0f, 110.0f, 15.0);
    s.step("dig", 60.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const float bed = f.elevation(gLook.dir, 0.0f);
        ApplyTerrainEdit(*c.body, TerrainEdit{ Vector3Scale(gLook.dir, f.radius + bed - 3.5f), 2.5f, -1.0f, true }, EditCause::Test);
        return true;
    });
    Shot6504(s, "after3s", 80.0f, 110.0f, 3.0);
    Shot6504(s, "after20s", 80.0f, 110.0f, 17.0);
    Shot6504(s, "after60s_side", 140.0f, 40.0f, 40.0);
}

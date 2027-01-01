// diag/s0-beach (temporary, never merge): five beaches of the home planet (--seed), the window only standing: which shore
// columns dry out, where their water goes, and how far the water's edge moves. Prints lines; judges nothing.
// S0DIAG_COAST=<0..4> one beach only.
#include "scenario.h"
#include "jobsystem.h"
#include "rivers.h"
#include "s0save.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0world.h"
#include "voxel.h"
#include "bodies.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

namespace {

constexpr int kRegion = s0world::kPlanetRegion, kMid = kRegion / 2;

struct P { float x = 0, y = 0; }; // metres east and north of the start

struct Coast {
    const char* kind;
    Vector3 dir;        // the start, on the shore
    float deepest;      // lowest ground within 128 m
};

struct Ctx {
    const PlanetField* f;
    Planetoid* body;
    JobSystem* js;
    s0world::Anchor an;
    std::shared_ptr<s0source::Source> src;
    s0source::Region reg;
    std::map<std::pair<int, int>, std::vector<s0sites::Column>> chunks;
    std::string tag;

    Vector3 dirAt(P p) const {
        return Vector3Normalize(Vector3Add(Vector3Scale(an.up, f->radius), Vector3Add(Vector3Scale(an.east, p.x), Vector3Scale(an.north, p.y))));
    }
    float elev(P p) const { return f->elevation(dirAt(p), 0.0f); }
    Vector3 player(P p) const { return Vector3Scale(dirAt(p), f->radius + std::max(elev(p), 0.0f) + 2.0f); }
    const s0sites::Column& gen(int i, int j) {
        auto& c = chunks[{ i / s0sites::kChunk, j / s0sites::kChunk }];
        if (c.empty()) {
            c.resize((size_t)s0sites::kChunk * s0sites::kChunk);
            src->chunk(i / s0sites::kChunk, j / s0sites::kChunk, c.data());
        }
        return c[(size_t)(j % s0sites::kChunk) * s0sites::kChunk + i % s0sites::kChunk];
    }
};

void Step(Ctx& c, s0world::World& w, P p, double sim = 0.025) {
    w.Step(*c.body, c.player(p), sim);
    w.Wait();
}

void Ready(Ctx& c, s0world::World& w, P p) {
    for (int n = 0; n < 600000 && !w.view().now; ++n) {
        Step(c, w, p, 0.0);
        std::this_thread::yield();
    }
}

void Run(Ctx& c, s0world::World& w, P p, int ticks) {
    Ready(c, w, p);
    for (int n = 0; n < ticks; ++n) Step(c, w, p);
}

struct Cell { int64_t um = 0, bed = 0; };
constexpr int kN = 256, kHalf = kN / 2;
constexpr int64_t kWet = 20000; // 2 cm

struct Snap {
    int tick = 0;
    float floorM = 0;
    std::vector<Cell> c;
    s0sites::Ledger l;
    int64_t err = 0, total = 0;
};

Snap Take(Ctx&, s0world::World& w, int tick) {
    Snap s;
    const s0sites::Site* site = w.site();
    s.tick = tick;
    s.floorM = w.view().floorRadius;
    s.l = site->ledger();
    s.err = site->massErrorUm();
    s.total = site->totalUm();
    s.c.resize((size_t)kN * kN);
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) site->columnWater(kMid - kHalf + x, kMid - kHalf + y, s.c[(size_t)y * kN + x].um, s.c[(size_t)y * kN + x].bed);
    return s;
}

// metres from (x, y) to the nearest wet column
float ToWet(const Snap& s, int x, int y) {
    float best = 999.0f;
    for (int r = 1; r <= 40 && (float)r < best; ++r)
        for (int dy = -r; dy <= r; ++dy)
            for (int dx = -r; dx <= r; ++dx) {
                if (std::max(std::abs(dx), std::abs(dy)) != r) continue;
                const int a = x + dx, b = y + dy;
                if (a < 0 || b < 0 || a >= kN || b >= kN || s.c[(size_t)b * kN + a].um <= kWet) continue;
                best = std::min(best, std::hypot((float)dx, (float)dy));
            }
    return best;
}

double SurfM(const Ctx& c, const Snap& s, size_t q) { return (double)(s.floorM - c.f->radius) + (s.c[q].bed + s.c[q].um) * 1e-6; }
double BedM(const Ctx& c, const Snap& s, size_t q) { return (double)(s.floorM - c.f->radius) + s.c[q].bed * 1e-6; }

void Report(Ctx& c, const Snap& a, const Snap& s, const std::vector<char>& drySet1200) {
    int dried = 0, far2 = 0, newWet = 0, bare = 0, bareFar2 = 0, wet = 0, back = 0, set = 0, below = 0;
    double lost = 0, deepest = 0, retreat = 0, bareDist = 0, sum = 0, sum0 = 0, driedSurf = -1e9, driedSurfMin = 1e9;
    // by what the source says of the dried column: generated sea, generated dry (filled by the flood), flow (river)
    int kSea = 0, kFlood = 0, kFlow = 0, kOther = 0;
    for (int y = 0; y < kN; ++y)
        for (int x = 0; x < kN; ++x) {
            const size_t q = (size_t)y * kN + x;
            const Cell &b = a.c[q], &k = s.c[q];
            sum += k.um * 1e-6;
            sum0 += b.um * 1e-6;
            wet += k.um > kWet;
            newWet += b.um <= kWet && k.um > 100000;
            if (!drySet1200.empty() && drySet1200[q]) { ++set; back += k.um > kWet; }
            if (k.um <= 5000 && BedM(c, s, q) < -0.05) {
                ++bare;
                const float d = ToWet(s, x, y);
                bareFar2 += d > 2.0f;
                bareDist = std::max(bareDist, (double)d);
            }
            if (b.um > 100000 && k.um <= kWet) {
                ++dried;
                lost += (b.um - k.um) * 1e-6;
                deepest = std::max(deepest, b.um * 1e-6);
                const float d = ToWet(s, x, y);
                far2 += d > 2.0f;
                retreat = std::max(retreat, (double)d);
                below += BedM(c, s, q) < -0.05;
                driedSurf = std::max(driedSurf, SurfM(c, a, q));
                driedSurfMin = std::min(driedSurfMin, SurfM(c, a, q));
                const s0sites::Column& g = c.gen(kMid - kHalf + x, kMid - kHalf + y);
                if (g.flow != s0sites::Flow::None) ++kFlow;
                else if (g.depthUm > 0 && std::fabs(s.floorM - c.f->radius + (g.bedUm + g.depthUm) * 1e-6) < 0.02) ++kSea;
                else if (g.depthUm == 0) ++kFlood;
                else ++kOther;
            }
        }
    const s0sites::Ledger &l = s.l, &m = a.l;
    printf("T %s t=%d: err %lld um; window total %+.1f m3 (gen %+.1f seaSunk %+.1f sunk %+.1f left %+.1f src %+.1f evap %+.1f edits %+.1f); "
           "box water %+.1f m3, wet cols %d (start %+d)\n",
           c.tag.c_str(), s.tick, (long long)s.err, (s.total - a.total) * 1e-6, (l.generated - m.generated) * 1e-6, (l.seaSunk - m.seaSunk) * 1e-6,
           (l.sunk - m.sunk) * 1e-6, (l.leftEdges - m.leftEdges) * 1e-6, (l.sourced - m.sourced) * 1e-6, (l.evaporated - m.evaporated) * 1e-6,
           (l.edits - m.edits) * 1e-6, sum - sum0, wet, wet - [&] { int n = 0; for (const Cell& k : a.c) n += k.um > kWet; return n; }());
    printf("D %s t=%d: dried %d (%.1f m3, max depth %.3f m; ground under sea %d; start surf [%.3f, %.3f]; src: sea %d flood %d river %d other %d), "
           "edge retreat max %.1f m, >2 m %d; newly wet %d; bare under sea %d, >2 m from water %d, max %.1f m; of t1200 dried %d wet again %d\n",
           c.tag.c_str(), s.tick, dried, lost, deepest, below, dried ? driedSurfMin : 0.0, dried ? driedSurf : 0.0, kSea, kFlood, kFlow, kOther,
           retreat, far2, newWet, bare, bareFar2, bareDist, set, back);
    fflush(stdout);
}

// the deepest of the dried columns and its neighbours, over time
void Detail(Ctx& c, const std::vector<Snap>& snaps, const std::vector<char>& dried) {
    const Snap& a = snaps.front();
    std::vector<std::pair<int64_t, size_t>> worst;
    for (size_t q = 0; q < dried.size(); ++q)
        if (dried[q]) worst.push_back({ -a.c[q].um, q });
    std::sort(worst.begin(), worst.end());
    for (size_t n = 0; n < worst.size() && n < 3; ++n) {
        const size_t q = worst[n].second;
        const int x = (int)(q % kN), y = (int)(q / kN);
        const char* names[] = { "self", "W", "E", "S", "N" };
        const int off[5][2] = { { 0, 0 }, { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 } };
        for (int d = 0; d < 5; ++d) {
            const int a2 = x + off[d][0], b2 = y + off[d][1];
            if (a2 < 0 || b2 < 0 || a2 >= kN || b2 >= kN) continue;
            const size_t p = (size_t)b2 * kN + a2;
            const s0sites::Column& g = c.gen(kMid - kHalf + a2, kMid - kHalf + b2);
            printf("COL %s (%d, %d) %s: gen bed %.3f depth %.3f flow %d underSea %d cut %.3f roof %d..%d; site bed", c.tag.c_str(), x - kHalf, y - kHalf,
                   names[d], a.floorM - c.f->radius + g.bedUm * 1e-6, g.depthUm * 1e-6, (int)g.flow, (int)g.underSea, g.cutUm * 1e-6, g.roofK0, g.roofK1);
            printf(" %.3f; depth@t", BedM(c, a, p));
            for (const Snap& s : snaps) printf(" %d:%.3f", s.tick, s.c[p].um * 1e-6);
            printf("\n");
        }
    }
    fflush(stdout);
}

// shore points of gentle sea beds: the ground within 128 m goes no deeper than 12 m and at least 3 m under the sea
std::vector<Coast> FindBeaches(const PlanetField& f) {
    const float R = f.radius;
    uint64_t x = 0x9e3779b97f4a7c15ull;
    auto rnd = [&x] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return (float)((x >> 11) % 2000001) / 1000000.0f - 1.0f; };
    std::vector<Coast> out;
    Coast first{ "b0", {}, -1e9f }; // the 6493 re-check's "beach": the gentlest of the first 150 shore points
    std::vector<Coast> others;
    int found = 0;
    for (int n = 0; n < 40000 && found < 150; ++n) {
        Vector3 d{ rnd(), rnd(), rnd() };
        const float len = Vector3Length(d);
        if (len < 0.1f || len > 1.0f) continue;
        d = Vector3Scale(d, 1.0f / len);
        const float e = f.elevation(d, 0.0f);
        if (e > -1.0f || e < -15.0f) continue;
        const s0world::Anchor a = s0world::AnchorAt(Vector3Scale(d, R), R);
        auto at = [&](float px, float py) {
            return Vector3Normalize(Vector3Add(Vector3Scale(a.up, R), Vector3Add(Vector3Scale(a.east, px), Vector3Scale(a.north, py))));
        };
        Vector3 shore{};
        bool hit = false;
        for (int k = 0; k < 8 && !hit; ++k)
            for (float r = 4; r <= 120 && !hit; r += 4) {
                const Vector3 q = at(r * std::cos(k * 0.785398f), r * std::sin(k * 0.785398f));
                if (f.elevation(q, 0.0f) > 0.3f) { shore = q; hit = true; }
            }
        if (!hit) continue;
        ++found;
        const s0world::Anchor s = s0world::AnchorAt(Vector3Scale(shore, R), R);
        float low = 1e9f;
        int wet = 0, all = 0;
        for (float py = -128; py <= 128; py += 16)
            for (float px = -128; px <= 128; px += 16) {
                const float v = f.elevation(Vector3Normalize(Vector3Add(Vector3Scale(s.up, R), Vector3Add(Vector3Scale(s.east, px), Vector3Scale(s.north, py)))), 0.0f);
                low = std::min(low, v);
                wet += v < 0;
                ++all;
            }
        if (wet < all / 5 || wet > all * 4 / 5 || low >= -3) continue;
        if (low > first.deepest) first = { "b0", shore, low };
        if (low > -12) others.push_back({ "b", shore, low });
    }
    out.push_back(first);
    static const char* names[] = { "b1", "b2", "b3", "b4" };
    for (const Coast& o : others) { // in the order found, 1 km or more apart
        bool apart = true;
        for (const Coast& p : out) apart &= Vector3Length(Vector3Subtract(o.dir, p.dir)) * R > 1000.0f;
        if (!apart) continue;
        out.push_back({ names[out.size() - 1], o.dir, o.deepest });
        if (out.size() == 5) break;
    }
    return out;
}

void Diag(ScenarioCtx& sc) {
    const PlanetField& f = *sc.field;
    JobSystem js(8);
    const std::vector<Coast> coasts = FindBeaches(f);
    const char* only = getenv("S0DIAG_COAST");
    for (size_t n = 0; n < coasts.size(); ++n) {
        if (only && atoi(only) != (int)n) continue;
        const Coast& co = coasts[n];
        Ctx c{};
        c.f = &f;
        c.body = sc.body;
        c.js = &js;
        c.an = s0world::AnchorAt(Vector3Scale(co.dir, f.radius), f.radius);
        c.reg = s0source::FitRegion(f, c.an.up, kRegion, kRegion);
        std::string why;
        std::shared_ptr<const PlanetField> pf = std::dynamic_pointer_cast<const PlanetField>(sc.body->field);
        c.src = s0source::Make(pf, sc.body->edits, c.reg, &why);
        if (!c.src) { printf("T: no source %s\n", why.c_str()); continue; }
        c.tag = "seed " + std::to_string(sc.body->seed) + " " + co.kind;
        printf("COAST %s: dir %.6f %.6f %.6f, lowest within 128 m %.2f, radius %.0f, region floor %.1f, elevation at start %.2f\n", c.tag.c_str(),
               co.dir.x, co.dir.y, co.dir.z, co.deepest, f.radius, c.reg.floorM, c.f->elevation(co.dir, 0.0f));
        const P home{};
        auto w = std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js);
        Ready(c, *w, home);
        std::vector<Snap> snaps{ Take(c, *w, 0) };
        std::vector<char> dried1200;
        Report(c, snaps[0], snaps[0], dried1200);
        int at = 0;
        for (const int t : { 300, 600, 1200, 2400, 4800 }) {
            for (; at < t; ++at) Step(c, *w, home);
            snaps.push_back(Take(c, *w, t));
            if (t == 1200) {
                dried1200.assign((size_t)kN * kN, 0);
                for (size_t q = 0; q < dried1200.size(); ++q) dried1200[q] = snaps[0].c[q].um > 100000 && snaps.back().c[q].um <= kWet;
            }
            Report(c, snaps[0], snaps.back(), dried1200);
        }
        Detail(c, snaps, dried1200);
    }
}

} // namespace

SCENARIO("diag/s0-beach") {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3500.0;
    s.record = false;
    s.step("beaches", 3000.0, [](ScenarioCtx& c) {
        Diag(c);
        return true;
    });
}

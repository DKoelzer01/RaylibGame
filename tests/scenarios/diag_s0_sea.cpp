// diag/s0-sea (#6493, temporary, never merge): the real s0source sea at coasts of the home planet (--seed). Walks move the
// window; saves and loads go through s0save. Prints CHK lines; judges nothing.
// S0DIAG_COAST=<0..> one coast only. S0DIAG_PART=walk|save.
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
// the 256 x 256 round the start
std::vector<Cell> Cells(Ctx&, s0world::World& w) {
    std::vector<Cell> out;
    const s0sites::Site* s = w.site();
    if (!s) return out;
    out.reserve(256 * 256);
    for (int j = kMid - 128; j < kMid + 128; ++j)
        for (int i = kMid - 128; i < kMid + 128; ++i) {
            Cell k;
            s->columnWater(i, j, k.um, k.bed);
            out.push_back(k);
        }
    return out;
}

void Check(Ctx& c, s0world::World& w, const char* label, const std::vector<Cell>* was = nullptr) {
    const s0sites::Site* s = w.site();
    if (!s) { printf("CHK %s %s: no site\n", c.tag.c_str(), label); return; }
    const float floorM = w.view().floorRadius - c.f->radius;
    const s0sites::Ledger l = s->ledger();
    // every visited column of the region
    int64_t deepUm = 0, deepBed = 0;
    int di = 0, dj = 0, held = 0, n60 = 0, high = 0;
    double highest = -1e9;
    int hi = 0, hj = 0;
    for (int j = 0; j < kRegion; ++j)
        for (int i = 0; i < kRegion; ++i) {
            if (!s->holds(i, j)) continue;
            ++held;
            int64_t um = 0, bed = 0;
            s->columnWater(i, j, um, bed);
            if (um > deepUm) { deepUm = um; deepBed = bed; di = i; dj = j; }
            n60 += um > 60000000;
            const double surf = floorM + (bed + um) * 1e-6, bedM = floorM + bed * 1e-6;
            if (bedM < -0.3 && um > 50000) {
                const s0sites::Column& g = c.gen(i, j);
                if (g.flow != s0sites::Flow::None) continue;
                if (surf > 0.5) ++high;
                if (surf > highest) { highest = surf; hi = i; hj = j; }
            }
        }
    printf("CHK %s %s: err %lld um, total %.1f m3, gen %.1f seaSunk %.1f sunk %.1f left %.1f src %.1f evap %.1f edits %.1f; win (%d, %d) moves %d; "
           "held %d, tallest %.2f m at (%d, %d) bed %.2f surf %.2f, >60m %d; sea-bed cols surf>0.5: %d, highest %.3f at (%d, %d)\n",
           c.tag.c_str(), label, (long long)s->massErrorUm(), s->totalUm() * 1e-6, l.generated * 1e-6, l.seaSunk * 1e-6, l.sunk * 1e-6,
           l.leftEdges * 1e-6, l.sourced * 1e-6, l.evaporated * 1e-6, l.edits * 1e-6, w.view().originX, w.view().originY, s->moves(),
           held, deepUm * 1e-6, di - kMid, dj - kMid, floorM + deepBed * 1e-6, floorM + (deepBed + deepUm) * 1e-6, n60, high, highest, hi - kMid, hj - kMid);
    // the generated sea round the start as it is now
    const std::vector<Cell> is = Cells(c, w);
    int sea = 0, offUp = 0, offDown = 0, dry = 0, landWet = 0, landN = 0, moved = 0, newDry = 0, newWet = 0, bedMoved = 0;
    double mn = 0, mx = 0, maxDiff = 0, sumUm = 0, sumWas = 0;
    int mi = 0, mj = 0;
    for (int y = 0; y < 256; ++y)
        for (int x = 0; x < 256; ++x) {
            const size_t q = (size_t)y * 256 + x;
            const int i = kMid - 128 + x, j = kMid - 128 + y;
            const s0sites::Column& g = c.gen(i, j);
            const double gs = floorM + (g.bedUm + g.depthUm) * 1e-6;
            const Cell& k = is[q];
            sumUm += (double)k.um;
            if (g.depthUm > 0 && std::fabs(gs) < 0.02) {
                ++sea;
                if (k.um < 50000 && g.depthUm > 100000) ++dry;
                else if (k.um >= 50000) {
                    const double surf = floorM + (k.bed + k.um) * 1e-6;
                    offUp += surf > 0.1;
                    offDown += surf < -0.1;
                    mn = std::min(mn, surf);
                    mx = std::max(mx, surf);
                }
            } else if (g.depthUm == 0 && floorM + g.bedUm * 1e-6 > 0.1) {
                ++landN;
                landWet += k.um > 50000;
            }
            if (was && !was->empty()) {
                const Cell& b = (*was)[q];
                sumWas += (double)b.um;
                const double d = (k.um - b.um) * 1e-6;
                moved += std::fabs(d) > 0.05;
                bedMoved += std::llabs(k.bed - b.bed) > 30000;
                newDry += b.um > 100000 && k.um < 20000;
                newWet += b.um < 20000 && k.um > 100000;
                if (std::fabs(d) > std::fabs(maxDiff)) { maxDiff = d; mi = x - 128; mj = y - 128; }
            }
        }
    printf("SEA %s %s: gen-sea cols %d, dry %d, surf>+0.1 %d, <-0.1 %d, range [%.3f, %.3f]; land cols %d wet %d; box water %.1f m3",
           c.tag.c_str(), label, sea, dry, offUp, offDown, mn, mx, landN, landWet, sumUm * 1e-6);
    if (was && !was->empty())
        printf("; vs ref: %.1f m3, cols diff>5cm %d, newly dry %d, newly wet %d, bed moved %d, max %.3f m at (%d, %d)",
               (sumUm - sumWas) * 1e-6, moved, newDry, newWet, bedMoved, maxDiff, mi, mj);
    printf("\n");
    fflush(stdout);
}

// the path east along the shore from the start: metre steps along the contour 0.5 m over the sea
std::vector<P> Shore(Ctx& c, int metres) {
    std::vector<P> out{ P{} };
    P p{}, t{};
    for (int n = 0; n < metres; ++n) {
        const float gx = (c.elev({ p.x + 12, p.y }) - c.elev({ p.x - 12, p.y })) / 24, gy = (c.elev({ p.x, p.y + 12 }) - c.elev({ p.x, p.y - 12 })) / 24;
        const float g = std::hypot(gx, gy);
        P nt{ -gy / std::max(g, 1e-4f), gx / std::max(g, 1e-4f) };
        if (g < 1e-4f) nt = t.x == 0 && t.y == 0 ? P{ 1, 0 } : t;
        if (n && nt.x * t.x + nt.y * t.y < 0) { nt.x = -nt.x; nt.y = -nt.y; }
        t = nt;
        p = { p.x + t.x, p.y + t.y };
        if (g > 1e-4f) {
            const float k = std::clamp((c.elev(p) - 0.5f) / g, -0.7f, 0.7f);
            p = { p.x - k * gx / g, p.y - k * gy / g };
        }
        if (std::fabs(p.x) > 380 || std::fabs(p.y) > 380) break;
        out.push_back(p);
    }
    return out;
}

// the path, `ticks` ticks a metre
void Walk(Ctx& c, s0world::World& w, const std::vector<P>& path, bool back, int ticks) {
    int moves = w.site() ? w.site()->moves() : 0;
    int64_t err = w.site() ? w.site()->massErrorUm() : 0;
    for (size_t n = 0; n < path.size(); ++n) {
        const P p = path[back ? path.size() - 1 - n : n];
        for (int k = 0; k < ticks; ++k) {
            Step(c, w, p);
            const s0sites::Site* s = w.site();
            if (!s) continue;
            if (s->moves() != moves || s->massErrorUm() != err) {
                printf("MOVE %s at (%.0f, %.0f) win (%d, %d) move %d: err %lld um (was %lld), total %.1f\n", c.tag.c_str(), p.x, p.y, w.view().originX,
                       w.view().originY, s->moves(), (long long)s->massErrorUm(), (long long)err, s->totalUm() * 1e-6);
                moves = s->moves();
                err = s->massErrorUm();
            }
        }
    }
}

std::vector<P> East(int metres, float dx, float dy) {
    std::vector<P> out;
    for (int n = 0; n <= metres; ++n) out.push_back({ dx * n, dy * n });
    return out;
}

std::unique_ptr<s0world::World> Fresh(Ctx& c) { return std::make_unique<s0world::World>(s0world::PlanetMaker(), c.js); }

// save, load into a new World
std::unique_ptr<s0world::World> Reload(Ctx& c, s0world::World& from) {
    const std::string path = (std::filesystem::temp_directory_path() / "s0diag-sea.s0").string();
    s0world::Saved out, in;
    from.Save(out);
    if (!s0save::Save(path, out) || s0save::Load(path, in) != s0save::Result::Ok) { printf("CHK %s: SAVE/LOAD FAILED\n", c.tag.c_str()); return nullptr; }
    printf("SAVE %s: saved %.1f m3, loaded %.1f m3\n", c.tag.c_str(), out.totalUm() * 1e-6, in.totalUm() * 1e-6);
    std::filesystem::remove(path);
    auto to = Fresh(c);
    to->Restore(std::move(in));
    return to;
}

void AfterLoad(Ctx& c, s0world::World& from, P at, const char* what) {
    const std::vector<Cell> before = Cells(c, from);
    char label[128];
    snprintf(label, sizeof label, "%s before-save", what);
    Check(c, from, label);
    auto to = Reload(c, from);
    if (!to) return;
    Ready(c, *to, at);
    snprintf(label, sizeof label, "%s loaded+0", what);
    Check(c, *to, label, &before);
    Run(c, *to, at, 40);
    snprintf(label, sizeof label, "%s loaded+40", what);
    Check(c, *to, label, &before);
    Run(c, *to, at, 560);
    snprintf(label, sizeof label, "%s loaded+600", what);
    Check(c, *to, label, &before);
}

// shore points: ground crosses the sea's surface, open sea near, land near
std::vector<Coast> FindCoasts(const PlanetField& f) {
    const float R = f.radius;
    uint64_t x = 0x9e3779b97f4a7c15ull;
    auto rnd = [&x] { x ^= x << 13; x ^= x >> 7; x ^= x << 17; return (float)((x >> 11) % 2000001) / 1000000.0f - 1.0f; };
    Coast gentle{ "beach", {}, -1e9f }, steep{ "steep", {}, 1e9f }, mid{ "mid", {}, 0 };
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
        if (wet < all / 5 || wet > all * 4 / 5) continue;
        if (low > gentle.deepest && low < -3) gentle = { "beach", shore, low };
        if (low < steep.deepest) steep = { "steep", shore, low };
        if (std::fabs(low + 20) < std::fabs(mid.deepest + 20)) mid = { "mid", shore, low };
    }
    std::vector<Coast> out{ gentle, mid, steep };
    // open sea: regions whose box (highest ground + 24 m) ends under the sea's surface, and one that only just holds it
    Coast lid{ "deep", {}, 0 }, deeper{ "deeper", {}, 0 };
    int tried = 0, under = 0, ocean = 0;
    for (int n = 0; n < 4000 && tried < 300; ++n) {
        Vector3 d{ rnd(), rnd(), rnd() };
        const float len = Vector3Length(d);
        if (len < 0.1f || len > 1.0f) continue;
        d = Vector3Scale(d, 1.0f / len);
        const float e = f.elevation(d, 0.0f);
        if (e > -1.0f) continue;
        ++tried;
        const s0source::Region r = s0source::FitRegion(f, d, kRegion, kRegion);
        const float top = r.floorM + (float)r.layers;
        ocean += 1;
        // open-sea spots whether or not a box ends under the sea (none should, after #6517)
        if (e < -5 && e > -40 && lid.deepest == 0) lid = { "deep", d, e };
        if (e < -130 && e > -200 && deeper.deepest == 0) deeper = { "deeper", d, e };
        if (top >= 0) continue;
        ++under;
    }
    printf("COAST ocean points %d, of them in a region whose box ends under sea level %d\n", ocean, under);
    out.push_back(lid);
    out.push_back(deeper);
    return out;
}

void Diag(ScenarioCtx& sc) {
    const PlanetField& f = *sc.field;
    JobSystem js(8);
    const std::vector<Coast> coasts = FindCoasts(f);
    const char* only = getenv("S0DIAG_COAST");
    const std::string part = getenv("S0DIAG_PART") ? getenv("S0DIAG_PART") : "walk";
    for (size_t n = 0; n < coasts.size(); ++n) {
        if (only && atoi(only) != (int)n) continue;
        const Coast& co = coasts[n];
        if (Vector3Length(co.dir) < 0.5f) continue;
        Ctx c{};
        c.f = &f;
        c.body = sc.body;
        c.js = &js;
        c.an = s0world::AnchorAt(Vector3Scale(co.dir, f.radius), f.radius);
        c.reg = s0source::FitRegion(f, c.an.up, kRegion, kRegion);
        std::string why;
        std::shared_ptr<const PlanetField> pf = std::dynamic_pointer_cast<const PlanetField>(sc.body->field);
        c.src = s0source::Make(pf, sc.body->edits, c.reg, &why);
        if (!c.src) { printf("CHK: no source %s\n", why.c_str()); continue; }
        c.tag = "seed " + std::to_string(sc.body->seed) + " " + co.kind;
        printf("COAST %s: dir %.6f %.6f %.6f, lowest within 128 m %.2f, region floor %.1f layers %d clipped %d, elevation at start %.2f\n",
               c.tag.c_str(), co.dir.x, co.dir.y, co.dir.z, co.deepest, c.reg.floorM, c.reg.layers, (int)c.reg.clipped, c.elev({}));
        const P home{};
        if (part == "walk") {
            // control: standing for about as long as the first walk takes
            {
                auto w = Fresh(c);
                Run(c, *w, home, 200);
                const std::vector<Cell> start = Cells(c, *w);
                Check(c, *w, "stay start");
                Run(c, *w, home, 1200);
                Check(c, *w, "stay +1200", &start);
            }
            auto w = Fresh(c);
            Run(c, *w, home, 200);
            const std::vector<Cell> start = Cells(c, *w);
            Check(c, *w, "walk start");
            // +80 m and back, east then north: whichever way the shore lies, the window moves
            for (const auto& [name, dx, dy] : { std::tuple{ "east80", 1.0f, 0.0f }, std::tuple{ "north80", 0.0f, 1.0f }, std::tuple{ "west80", -1.0f, 0.0f } }) {
                const std::vector<P> path = East(80, dx, dy);
                Walk(c, *w, path, false, 4);
                Check(c, *w, (std::string(name) + " out").c_str(), &start);
                Walk(c, *w, path, true, 4);
                Run(c, *w, home, 200);
                Check(c, *w, (std::string(name) + " back").c_str(), &start);
            }
            const std::vector<P> shore = co.deepest < -0.1f && std::string(co.kind).rfind("deep", 0) == 0 ? East(380, 1, 0) : Shore(c, 500);
            printf("PATH %s: %zu m along the shore, to (%.0f, %.0f)\n", c.tag.c_str(), shore.size() - 1, shore.back().x, shore.back().y);
            for (int lap = 0; lap < 2; ++lap) {
                Walk(c, *w, shore, false, 4);
                Check(c, *w, "shore far", &start);
                Walk(c, *w, shore, true, 4);
                Run(c, *w, home, 200);
                Check(c, *w, "shore back", &start);
            }
            Run(c, *w, home, 2000);
            Check(c, *w, "shore back +2000", &start);
        } else {
            { // standing, then twice over
                auto w = Fresh(c);
                Run(c, *w, home, 200);
                AfterLoad(c, *w, home, "standing");
                auto a = Reload(c, *w);
                Ready(c, *a, home);
                auto b = Reload(c, *a);
                Ready(c, *b, home);
                auto d = Reload(c, *b);
                Run(c, *d, home, 200);
                Check(c, *d, "three loads in a row");
            }
            for (const auto& [name, dx, dy] : { std::tuple{ "after-move-east", 1.0f, 0.0f }, std::tuple{ "after-move-north", 0.0f, 1.0f } }) {
                auto w = Fresh(c);
                Run(c, *w, home, 200);
                const int moves = w->site()->moves();
                P p{};
                for (int m = 1; m <= 120 && w->site()->moves() == moves; ++m)
                    for (int k = 0; k < 4 && w->site()->moves() == moves; ++k) { p = { dx * m, dy * m }; Step(c, *w, p); }
                AfterLoad(c, *w, p, name);
            }
            { // while the next window builds
                auto w = Fresh(c);
                Run(c, *w, home, 200);
                P p{};
                for (int m = 1; m <= 120 && !w->site()->building(); ++m) { p = { (float)-m, 0 }; Step(c, *w, p); }
                AfterLoad(c, *w, p, "while-building");
            }
            { // after +80 m and back
                auto w = Fresh(c);
                Run(c, *w, home, 200);
                Walk(c, *w, East(80, 1, 0), false, 4);
                Walk(c, *w, East(80, 1, 0), true, 4);
                AfterLoad(c, *w, home, "walked-back");
            }
            { // far along the shore, loaded there, then walked home
                auto w = Fresh(c);
                Run(c, *w, home, 200);
                const std::vector<Cell> start = Cells(c, *w);
                const std::vector<P> shore = std::string(co.kind).rfind("deep", 0) == 0 ? East(380, 1, 0) : Shore(c, 400);
                Walk(c, *w, shore, false, 4);
                Check(c, *w, "far before-save", nullptr);
                auto to = Reload(c, *w);
                Run(c, *to, shore.back(), 40);
                Check(c, *to, "far loaded");
                Walk(c, *to, shore, true, 4);
                Run(c, *to, home, 200);
                Check(c, *to, "far loaded, walked home", &start);
                AfterLoad(c, *to, home, "home again");
            }
        }
    }
}

} // namespace

SCENARIO("diag/s0-sea") {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 3500.0;
    s.record = false;
    s.step("coasts", 3000.0, [](ScenarioCtx& c) {
        Diag(c);
        return true;
    });
}

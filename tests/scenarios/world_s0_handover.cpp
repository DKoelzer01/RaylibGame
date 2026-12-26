// world/s0-handover (#5854): "S0 only", a far teleport to a river and to a sea shore. Before the window: underwater, current,
// level, bucket and pump answer from the generated water and the book holds what was taken. When the window is in: the book
// is paid, a bucket filled before is emptied into the window and one is filled and emptied there, with the exact total
// checked against the sites' ledgers, and the step between the generated water's surface and the window's is measured (mark: at most 5 cm at the shore;
// reported, not judged).
#include "scenario.h"
#include "factorywater.h"
#include "fluid.h"
#include "rivers.h"
#include "s0terrain.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include "s0surface.h"
#include "terraintool.h"
#include "gputimer.h"
#include "perf_budget.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

struct State {
    Vector3 wet{}, eye{}, target{}, up{}; // body-local
    double arrived = 0.0;
    bool found = false;
} H;
int64_t gNet = 0; // what buckets and pumps have poured (+) or taken (-) since the start

// the generated sea's or inland water's level in direction d, as a radius, over whatever ground
float WaterLevel(const PlanetField& f, Vector3 d) {
    float surface = f.seaLevelRadius();
    if (f.inlandWaterNear(d, 0.0f)) {
        const float w = f.waterElevation(d);
        if (w != PlanetField::kNoWater) surface = std::max(surface, f.seaLevelRadius() + w);
    }
    return surface;
}

// the generated water's surface radius in direction d; 0: dry
float GeneratedSurface(const PlanetField& f, Vector3 d) {
    const float surface = WaterLevel(f, d);
    return surface > f.radius + f.elevation(d) ? surface : 0.0f;
}

// The river at census link 331417 (the S0 spot's, GPU job 2079's), seed 42.
bool FindCensus(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const Vector3 d = s0terrain::DirAt(0.0f, 0.0f, f.radius);
    const RiverNetwork* net = f.rivers();
    if (!net) return false;
    const RiverNetwork::Hit hit = net->nearest(d, 60.0f);
    const float surface = GeneratedSurface(f, d), bed = f.radius + f.elevation(d);
    if (!hit.found || surface <= 0.0f) return false;
    H.wet = Vector3Scale(d, std::max(surface - 0.3f, bed + 0.2f));
    H.up = d;
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, hit.down));
    Vector3 bank = d;
    for (float out = 2.0f; out < 200.0f; out += 2.0f) {
        bank = Vector3Normalize(Vector3Add(d, Vector3Scale(side, out / f.radius)));
        if (GeneratedSurface(f, bank) <= 0.0f) break;
    }
    H.eye = Vector3Scale(bank, f.radius + f.elevation(bank) + 1.7f);
    H.target = H.wet;
    return true;
}

// A wet point and an eye on the bank beside it, 800 m or more from the start (another S0 region).
bool Find(ScenarioCtx& c, bool river) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    const float R = f.radius;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 800.0f; r < 6000.0f; r += 10.0f)
        for (int k = 0; k < 64; ++k) {
            const float a = 2.0f * PI * k / 64.0f;
            const Vector3 out = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(out, r / R)));
            const float surface = GeneratedSurface(f, d), bed = R + f.elevation(d);
            if (surface <= 0.0f || surface - bed < 1.0f) continue;
            if (river ? !(net && f.waterSourceAt(d).kind == 1 && net->nearest(d, 60.0f).depth >= 1.0f)
                      : !(f.waterSourceAt(d).kind == 0 && f.elevation(d) < -1.0f)) continue;
            H.wet = Vector3Scale(d, std::max(surface - 0.3f, bed + 0.2f));
            H.up = d;
            // back toward the start until the ground is dry
            Vector3 bank = d;
            for (float back = 2.0f; back < 200.0f; back += 2.0f) {
                bank = Vector3Normalize(Vector3Add(home, Vector3Scale(out, (r - back) / R)));
                if (GeneratedSurface(f, bank) <= 0.0f) break;
            }
            H.eye = Vector3Scale(bank, R + f.elevation(bank) + 1.7f);
            H.target = H.wet;
            return true;
        }
    return false;
}

// Exact, however the water has flowed: what every region's ledger booked as poured or taken, plus what is still on its way,
// is what the buckets and the pump did; and no region's water is off its ledger.
void CheckTotal(ScenarioCtx& c, const std::string& what) {
    int64_t edits = 0, error = 0;
    s0world::ForSave([&](uint64_t, s0sites::Site& site) {
        edits += site.ledger().edits;
        error += std::abs(site.massErrorUm());
    });
    const int64_t held = s0world::Active()->heldUm();
    c.check(what + ": exact total", edits + held == gNet && error == 0,
            "ledgers " + std::to_string(edits) + " + held " + std::to_string(held) + " = " + std::to_string(gNet) +
                " um, mass error " + std::to_string(error));
}

// Over the window's columns, its outer ring aside: |window surface - generated surface| where both are wet (generated: over the
// meshed ground). A shore column
// is one of those beside a column the window has dry.
void Measure(ScenarioCtx& c, const std::string& where) {
    const s0world::View v = s0world::Active()->view();
    const PlanetField& f = *c.field;
    const int W = v.window;
    std::vector<float> win((size_t)W * W, 0.0f), gen((size_t)W * W, 0.0f);
    const float floorM = std::round(v.floorRadius - v.anchor.radius);
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            if (!(*v.loaded)[q]) continue;
            const s0snap::Column& col = v.now->col[q];
            if (col.depthM > 0.02f || (*v.counted)[q] > 0) win[q] = v.floorRadius + (col.depthM > 0 ? col.surfM : col.bedM);
            const Vector3 p = Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
                                         Vector3Add(Vector3Scale(v.anchor.east, (float)(v.originX + i) + 0.5f - 0.5f * v.regionNx),
                                                    Vector3Scale(v.anchor.north, (float)(v.originY + j) + 0.5f - 0.5f * v.regionNy)));
            const Vector3 d = Vector3Normalize(p);
            // (#5854) wet where the level stands over the meshed ground: the analytic height is up to a metre off it
            const float level = WaterLevel(f, d);
            const int64_t ground = s0terrain::ScanColumn(f, c.body->edits.get(), d, floorM, v.layers)[0].z1Um;
            gen[q] = (double)ground < 1e6 * (level - f.radius - floorM) ? level : 0.0f;
        }
    std::vector<float> shore, open, all;
    int lost = 0, gained = 0;
    for (int j = 1; j < W - 1; ++j)
        for (int i = 1; i < W - 1; ++i) {
            const size_t q = (size_t)j * W + i;
            if (!(*v.loaded)[q]) continue;
            lost += gen[q] > 0 && win[q] <= 0;
            gained += gen[q] <= 0 && win[q] > 0;
            if (gen[q] <= 0 || win[q] <= 0) continue;
            const float step = std::fabs(win[q] - gen[q]);
            all.push_back(step);
            bool bank = false; // beside a column the window has dry
            for (const size_t n : { q - 1, q + 1, q - W, q + W }) bank = bank || ((*v.loaded)[n] && win[n] <= 0);
            (bank ? shore : open).push_back(step);
        }
    auto report = [&](const std::string& what, std::vector<float>& s) {
        c.metric(where + ": " + what + " columns", (float)s.size(), "columns", false);
        if (s.empty()) return;
        std::sort(s.begin(), s.end());
        c.metric(where + ": " + what + " level step, median", 100.0f * s[s.size() / 2], "cm");
        c.metric(where + ": " + what + " level step, 95th percentile", 100.0f * s[s.size() * 95 / 100], "cm");
        c.metric(where + ": " + what + " level step, max", 100.0f * s.back(), "cm");
        c.metric(where + ": " + what + " columns over 20 cm", (float)std::count_if(s.begin(), s.end(), [](float x) { return x > 0.2f; }), "columns");
        c.metric(where + ": " + what + " columns over 5 cm", (float)std::count_if(s.begin(), s.end(), [](float x) { return x > 0.05f; }), "columns");
    };
    report("shore", shore);
    report("open water", open); // (#5854) the mark: 95th percentile 5 cm, none over 20 cm
    report("wet", all);
    c.metric(where + ": wet columns the window has dry", (float)lost, "columns");
    c.metric(where + ": dry columns the window has wet", (float)gained, "columns");
    c.check(where + ": the window has a shore to measure", !shore.empty(), std::to_string(shore.size()));
}

void Visit(ScenarioDef& s, const std::string& where, bool river, bool census = false) {
    s.step(where + ": teleport", 30.0, [where, river, census](ScenarioCtx& c) {
        H = State{};
        H.found = census ? FindCensus(c) : Find(c, river);
        if (!c.check(where + " found", H.found)) return true;
        c.camera(H.eye, H.target, H.up);
        return true;
    });
    s.step(where + ": before the window", 10.0, [where, river](ScenarioCtx& c) {
        if (!H.found) return true;
        c.camera(H.eye, H.target, H.up);
        if (c.t < 0.2) return false; // a frame with the player there
        H.arrived = c.T;
        if (!c.check(where + ": no window yet", s0world::NoWindow(*c.body, H.wet))) return true;
        c.check(where + ": underwater", IsUnderwaterAt(*c.body, H.wet));
        c.check(where + ": level (pressure)", Fluid::PressureAt(*c.body, H.wet) > 0.0f);
        c.check(where + ": level (water near)", Fluid::WaterAt(*c.body, H.wet, 1.0f) > 0.0f);
        if (river) c.check(where + ": current", Vector3Length(RiverCurrent(c.body, c.body->toWorld(H.wet))) > 0.0f);
        const int64_t bucket = factorywater::Scoop(*c.body, H.wet);
        c.check(where + ": the bucket fills", bucket == factorywater::kUmPerM3, std::to_string(bucket));
        const int64_t pumped = factorywater::Take(*c.body, H.wet, 2.5f, 2 * factorywater::kUmPerM3, 77);
        c.check(where + ": the pump takes", pumped == 2 * factorywater::kUmPerM3, std::to_string(pumped));
        const int64_t poured = factorywater::Tip(*c.body, H.wet);
        c.check(where + ": the bucket empties", poured == factorywater::kUmPerM3, std::to_string(poured));
        const s0world::World* w = s0world::Active();
        c.check(where + ": the book has the pump's 2 m^3", w && w->earlyBook().sum() == -2 * factorywater::kUmPerM3,
                w ? std::to_string(w->earlyBook().sum()) : "no world");
        const int64_t carried = factorywater::Scoop(*c.body, H.wet); // emptied after the window is in
        c.check(where + ": a second bucket fills, to carry across", carried == factorywater::kUmPerM3, std::to_string(carried));
        gNet += poured - bucket - pumped - carried;
        return true;
    });
    s.step(where + ": the window is in", 600.0, [where](ScenarioCtx& c) {
        if (!H.found) return true;
        c.camera(H.eye, H.target, H.up);
        c.waitingForWall("the S0 window round the player");
        if (s0world::NoWindow(*c.body, H.wet) || !s0world::Active()->view().now) return false;
        c.metric(where + ": window ready after (sim s)", (float)(c.T - H.arrived), "s");
        c.metric(where + ": window ready after (wall s of this step)", (float)c.wall, "s"); // wall-clock: a metric
        Measure(c, where);
        return true;
    });
    s.step(where + ": the book is paid", 60.0, [where](ScenarioCtx& c) {
        if (!H.found) return true;
        c.camera(H.eye, H.target, H.up);
        c.waitingForWall("the step that takes the booked water");
        if (s0world::Active()->earlyBook().sum() != 0 || s0world::Active()->heldUm() != 0) return false;
        c.check(where + ": paid", true);
        CheckTotal(c, where + ": paid");
        return true;
    });
    // Across the hand-over: the carried bucket goes into the window, then one is filled there and emptied again.
    auto bucketStep = [&s, where](const std::string& what, bool scoop) {
        s.step(where + ": " + what, 60.0, [where, what, scoop](ScenarioCtx& c) {
            if (!H.found) return true;
            c.camera(H.eye, H.target, H.up);
            c.waitingForWall("the window's answer to the bucket");
            const int64_t um = scoop ? factorywater::Scoop(*c.body, H.wet) : factorywater::Tip(*c.body, H.wet);
            if (um == factorywater::kPending) return false;
            c.check(where + ": " + what, um == factorywater::kUmPerM3, std::to_string(um));
            if (um > 0) gNet += scoop ? -um : um;
            CheckTotal(c, where + ": " + what);
            return true;
        });
    };
    bucketStep("the carried bucket empties into the window", false);
    bucketStep("a bucket fills from the window", true);
    bucketStep("and empties there again", false);
}

} // namespace

SCENARIO("world/s0-handover") {
    s.tags = { "world", "water", "local" }; // local: the river's window settles for minutes
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.timeout = 800.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); gNet = 0; return c.T > 1.0 && WorldIdle(); });
    Visit(s, "sea", false);
    Visit(s, "river", true);
}

// (#5854) The same across the hand-over at the census river, for the step at the swap on seed 42.
SCENARIO("world/s0-handover-census") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.timeout = 800.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); gNet = 0; return c.T > 1.0 && WorldIdle(); });
    Visit(s, "census river", true, true);
}

// scratch (not for the PR): pictures of the census fall and the column speed after the swap
namespace {
struct Shots {
    int64_t tick0 = -1, lastTick = -1;
    int point = 0, view = 0, frames = 0;
    Vector3 eye[4], target{}, up{};
    std::vector<int64_t> last;
    std::vector<float> most;
} P;

void Speed(const std::string& tag) {
    s0world::Wait();
    const s0sites::Site* site = s0world::Active()->site();
    const swe::Hybrid& w = *site->window();
    const int W = s0world::Active()->view().window;
    const int64_t tick = (int64_t)w.tickNo();
    if (P.lastTick >= 0 && tick - P.lastTick < 40) return;
    std::vector<int64_t> now((size_t)W * W, INT64_MIN);
    for (int j = 1; j < W - 1; ++j)
        for (int i = 1; i < W - 1; ++i)
            if (w.columnWaterUm(i, j) > 20000) now[(size_t)j * W + i] = w.bedUm(i, j) + w.columnWaterUm(i, j);
    if (P.lastTick >= 0 && P.lastTick - P.tick0 < 2400)
        for (size_t q = 0; q < now.size(); ++q)
            if (now[q] != INT64_MIN && P.last[q] != INT64_MIN)
                P.most[q] = std::max(P.most[q], (float)(std::llabs(now[q] - P.last[q]) * 1e-4 / ((double)(tick - P.lastTick) / 40.0)));
    if (P.lastTick >= 0 && P.lastTick - P.tick0 < 2400 && tick - P.tick0 >= 2400) {
        std::vector<float> open, boxed;
        for (int j = 1; j < W - 1; ++j)
            for (int i = 1; i < W - 1; ++i) {
                if (now[(size_t)j * W + i] == INT64_MIN) continue;
                bool near = false;
                for (int y = std::max(0, j - 4); y <= std::min(W - 1, j + 4); ++y)
                    for (int x = std::max(0, i - 4); x <= std::min(W - 1, i + 4); ++x) near = near || w.boxAt(x, y) >= 0;
                (near ? boxed : open).push_back(P.most[(size_t)j * W + i]);
            }
        for (auto* v : { &open, &boxed }) {
            std::sort(v->begin(), v->end());
            const char* what = v == &open ? "away from boxes" : "at boxes";
            if (v->empty()) { printf("S0SPEED %s: %s: no columns\n", tag.c_str(), what); continue; }
            printf("S0SPEED %s: fastest 1 s level change in 60 s, %s: %zu columns, p95 %.2f, p99.9 %.2f, max %.2f cm/s, over 5 cm/s %lld\n", tag.c_str(),
                   what, v->size(), (*v)[v->size() * 95 / 100], (*v)[v->size() * 999 / 1000], v->back(),
                   (long long)std::count_if(v->begin(), v->end(), [](float x) { return x > 5.0f; }));
        }
        printf("S0SPEED %s: mass error %lld um\n", tag.c_str(), (long long)site->massErrorUm());
    }
    P.last = std::move(now);
    P.lastTick = tick;
}

void Cameras(ScenarioCtx& c) {
    const s0world::View v = s0world::Active()->view();
    const PlanetField& f = *c.field;
    const float R = v.anchor.radius;
    const Vector3 census = s0terrain::DirAt(0.0f, 0.0f, f.radius);
    const int px = (int)std::floor(Vector3DotProduct(Vector3Scale(census, R), v.anchor.east) + 0.5f * v.regionNx);
    const int py = (int)std::floor(Vector3DotProduct(Vector3Scale(census, R), v.anchor.north) + 0.5f * v.regionNy);
    const int fx = (px - 120) / 16 * 16 + 137, fy = (py - 120) / 16 * 16 + 120; // the measured fall, in region columns
    const Vector3 at = Vector3Add(Vector3Scale(v.anchor.up, R), Vector3Add(Vector3Scale(v.anchor.east, (float)fx + 0.5f - 0.5f * v.regionNx),
                                                                          Vector3Scale(v.anchor.north, (float)fy + 0.5f - 0.5f * v.regionNy)));
    const Vector3 d = Vector3Normalize(at);
    const RiverNetwork::Hit hit = f.rivers()->nearest(d, 60.0f);
    const Vector3 down = Vector3Normalize(hit.down), side = Vector3Normalize(Vector3CrossProduct(d, down));
    const float surf = GeneratedSurface(f, d) > 0 ? GeneratedSurface(f, d) : f.radius + f.elevation(d);
    P.up = d;
    P.target = Vector3Scale(d, surf);
    for (int k = 0; k < 2; ++k) {
        Vector3 bank = d;
        float out = 1.0f;
        for (; out < 60.0f; out += 1.0f) {
            bank = Vector3Normalize(Vector3Add(d, Vector3Scale(side, (k ? -out : out) / f.radius)));
            if (GeneratedSurface(f, bank) <= 0.0f) break;
        }
        bank = Vector3Normalize(Vector3Add(d, Vector3Add(Vector3Scale(side, (k ? -1.0f : 1.0f) * (out + 4.0f) / f.radius), Vector3Scale(down, 6.0f / f.radius))));
        P.eye[k] = Vector3Scale(bank, std::max(f.radius + f.elevation(bank), surf) + 3.5f);
    }
    const Vector3 below = Vector3Normalize(Vector3Add(d, Vector3Scale(down, 16.0f / f.radius)));
    P.eye[2] = Vector3Scale(below, std::max(f.radius + f.elevation(below), surf) + 7.0f);
    const Vector3 far = Vector3Normalize(Vector3Add(d, Vector3Add(Vector3Scale(down, 38.0f / f.radius), Vector3Scale(side, 6.0f / f.radius))));
    P.eye[3] = Vector3Scale(far, std::max(f.radius + f.elevation(far), surf) + 11.0f);
    printf("S0SHOT fall at region column (%d, %d), window origin (%d, %d), generated surface %.2f, bed %.2f\n", fx, fy, v.originX, v.originY,
           surf - f.radius, f.elevation(d));
}

// noon over the fall: 60 degrees up, from the south
void Noon(ScenarioCtx& c) {
    const Vector3 d = P.up;
    const Vector3 north = Vector3Normalize(Vector3Subtract(Vector3{ 0, 1, 0 }, Vector3Scale(d, d.y)));
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(d, 0.866f), Vector3Scale(north, -0.5f))));
}

BudgetFrames gFrames;

void Pictures(ScenarioDef& s, const std::string& tag, bool census, bool cost = false) {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 42;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.timeout = 3000.0;
    s.record = false;
    s.needsRender = true;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("teleport", 30.0, [tag, census](ScenarioCtx& c) {
        H = State{};
        P = Shots{};
        H.found = census ? FindCensus(c) : Find(c, true);
        c.check("found", H.found);
        terrainTool.noAim = true;
        if (H.found) c.camera(H.eye, H.target, H.up);
        return true;
    });
    s.step("the window is in", 1200.0, [census](ScenarioCtx& c) {
        c.camera(H.eye, H.target, H.up);
        c.waitingForWall("the S0 window");
        if (!H.found || s0world::NoWindow(*c.body, H.wet) || !s0world::Active()->view().now) return false;
        P.tick0 = (int64_t)s0world::Active()->view().now->tick;
        const int W = s0world::Active()->view().window;
        P.most.assign((size_t)W * W, 0.0f);
        printf("S0SHOT window in at tick %lld after %.0f wall s\n", (long long)P.tick0, c.wall);
        if (census) Cameras(c);
        return true;
    });
    s.step("run", 2400.0, [tag, census, cost](ScenarioCtx& c) {
        if (!H.found) return true;
        if (census) Noon(c);
        c.waitingForWall("the live window");
        if (!census) { c.camera(H.eye, H.target, H.up); Speed(tag); return P.lastTick - P.tick0 >= 2400; }
        struct Shot { int at, view; const char* name; };
        static const Shot plan[] = { { 40, 0, "001s_view0" }, { 400, 0, "010s_view0" }, { 410, 2, "010s_view2" }, { 420, 3, "010s_view40m" },
                                     { 1200, 0, "030s_view0" }, { 1210, 2, "030s_view2" }, { 1220, 3, "030s_view40m" } };
        if (cost) { // view2 only, 400 ticks in: 120 frames to settle, then 900 timed
            c.camera(P.eye[2], P.target, P.up);
            if ((int64_t)s0world::Active()->view().now->tick - P.tick0 < 400) return false;
            ++P.frames;
            if (P.frames == 1) { gFrames = BudgetFrames{}; GpuTimer_KeepOn(true); }
            if (P.frames == 120) GpuTimer_LogAndReset("S0COST warm");
            if (P.frames >= 120) gFrames.frame();
            if (P.frames < 1020) return false;
            GpuTimer_LogAndReset("S0COST view2");
            gFrames.report(c);
            std::vector<double> m = gFrames.ms;
            std::sort(m.begin(), m.end());
            printf("S0COST frame median %.3f ms p95 %.3f ms (%zu frames)\n", m[m.size() / 2], m[m.size() * 95 / 100], m.size());
            return true;
        }
        if (P.point >= 7) return true;
        if (false) { // view2 in motion: 50 frames, 4 ticks apart
            c.camera(P.eye[2], P.target, P.up);
            Speed(tag);
            const int64_t at = (int64_t)s0world::Active()->view().now->tick - P.tick0;
            const int i = P.point - 7;
            if (at < 1240 + 4 * i) return false;
            c.shot(tag + TextFormat("_motion_%02d", i), 100.0);
            printf("S0MOTION %02d tick %lld\n", i, (long long)at);
            return ++P.point == 57;
        }
        const Shot& sh = plan[P.point];
        c.camera(P.eye[sh.view], P.target, P.up);
        Speed(tag);
        const int64_t tick = (int64_t)s0world::Active()->view().now->tick;
        if (tick - P.tick0 < sh.at) return false;
        if (++P.frames < 2) return false;
        c.shot(tag + "_" + sh.name, 100.0);
        printf("S0SHOT %s %s at live tick %lld, ease %.2f\n", tag.c_str(), sh.name, (long long)(tick - P.tick0), s0surface::Window().ease);
        P.frames = 0;
        ++P.point;
        return false;
    });
}
} // namespace

SCENARIO("world/s0-shot-fall") { Pictures(s, getenv("S0_NOBUDGET") ? "settled" : "budget", true); }
SCENARIO("world/s0-cost-fall") { Pictures(s, "cost", true, true); }
SCENARIO("world/s0-shot-river") { Pictures(s, getenv("S0_NOBUDGET") ? "settled" : "budget", false); }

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
#include <raymath.h>
#include <algorithm>
#include <cmath>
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

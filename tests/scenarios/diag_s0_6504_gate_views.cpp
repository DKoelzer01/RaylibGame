// (#6504) DIAG, never merged: daylight pictures for the user of gate 2b's case (board 14031). Seed 42, the headless mine
// probe's dig (three r 3 m rooms under the deep lake, then the roof broken open with r 2 m) in the real game, S0 only. Views:
// the hole in the lake bed from above (over the water and under it), inside the mine, the lake's edge; at 10 s and 40 s after
// the roof breaks. Game actions and public state only, so it cherry-picks onto the branch with cure C. Judges nothing.
#include "scenario.h"
#include "s0sites.h"
#include "s0source.h"
#include "s0world.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "worldtypes.h"
#include "world.h"
#include "weather.h"
#include "rivers.h"
#include "raymath.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>

namespace {

Vector3 Offset(Vector3 d, float ex, float ny, float R) {
    const s0world::Anchor a = s0world::AnchorAt(Vector3Scale(d, R), R);
    return Vector3Normalize(Vector3Add(Vector3Scale(d, R), Vector3Add(Vector3Scale(a.east, ex), Vector3Scale(a.north, ny))));
}

// the probe's site: the first lake of r 20-90 m whose deepest sampled point is 10-30 m
bool PickLake(const PlanetField& f, float lo, float hi, Vector3& out, int& lake) {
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
        out = at, lake = id;
        return true;
    }
    return false;
}

struct State {
    Vector3 dir{}, hole{}, shoreDir{}; // the site, the dug column's centre, the nearest shore
    int lake = -1, kI = 0, kJ = 0, mark = 0, dig = 0, view = 0, round = 0;
    s0source::Region reg{};
    double bed = 0, level = 0, t0 = 0, viewT = -1;
    float shore = 0;
} g;

constexpr const char* kViews[] = { "1hole_over", "2hole_under", "3mine_lamp", "4edge", "5mine_nolamp" };
constexpr int kViewCount = 5;
constexpr int kMarks[] = { 400, 1600 }; // ticks after the roof breaks
constexpr const char* kMarkName[] = { "10s", "40s" };

int Tick() {
    const s0world::World* w = s0world::Active();
    return w && w->view().now ? (int)w->view().now->tick : 0;
}

std::string OutDir() {
    if (const char* e = std::getenv("RAYLIBGAME_6504_OUT")) return e;
    return std::filesystem::is_directory("/cache") ? "/cache/6504gateviews" : Scenario_RunDir() + "/shots";
}

void EyeLight(bool on) { // main.cpp reads it each frame: a light at the eye, for the mine only
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_CAMERA_LIGHT", on ? "1" : "");
#else
    if (on) setenv("RAYLIBGAME_CAMERA_LIGHT", "1", 1);
    else unsetenv("RAYLIBGAME_CAMERA_LIGHT");
#endif
}

// a point `east` / `north` metres from the dug column, `h` metres above its bed
Vector3 At(const ScenarioCtx& c, float east, float north, double h) {
    return Vector3Scale(Offset(g.hole, east, north, c.field->radius), c.field->radius + (float)(g.bed + h));
}

void Look(ScenarioCtx& c, int view) {
    const double depth = g.level - g.bed;
    Vector3 eye{}, target{};
    if (view == 0) eye = At(c, -5.0f, -5.0f, depth + 22.0), target = At(c, 0.0f, 0.0f, 0.0);
    else if (view == 1) eye = At(c, -3.0f, -3.0f, 5.0), target = At(c, 0.0f, 0.0f, -1.0);
    else if (view == 2 || view == 4) eye = At(c, 6.0f, 0.0f, -6.0), target = At(c, 0.0f, 0.0f, -2.5);
    else {
        const Vector3 in = Vector3Normalize(Vector3Subtract(g.shoreDir, g.hole)); // from the hole towards the shore
        const Vector3 out = Vector3Normalize(Vector3Add(g.shoreDir, Vector3Scale(in, 7.0f / c.field->radius)));
        const float ground = c.field->elevation(out, 0.0f);
        eye = Vector3Scale(out, c.field->radius + std::max((float)g.level, ground) + 6.0f);
        target = Vector3Scale(Vector3Normalize(Vector3Subtract(g.shoreDir, Vector3Scale(in, 8.0f / c.field->radius))), c.field->radius + (float)g.level);
    }
    c.camera(eye, target, Vector3Normalize(eye));
    EyeLight(view == 2);
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(g.dir, Offset(g.dir, -200.0f, -100.0f, c.field->radius))));
    Weather_Force((int)WeatherKind::Clear);
}

void Facts(const char* when) {
    s0world::Wait();
    const s0world::World* w = s0world::Active();
    if (!w || !w->site()) return;
    int64_t um = 0, bed = 0;
    w->site()->columnWater(g.kI, g.kJ, um, bed);
    std::printf("D6504V %s: tick +%d, hole column water %.2f m\n", when, g.dig ? Tick() - g.dig : -1, um * 1e-6);
    std::fflush(stdout);
}

void Dig(ScenarioCtx& c, float depth, float east, float radius) {
    TerrainEdit e{ At(c, east, 0.0f, -depth), radius, 0.0f };
    e.carve = true;
    ApplyTerrainEdit(*c.body, e, EditCause::Test);
}

// holds the current view until its terrain has had time to build, then saves the screen; true once all views are saved
bool Views(ScenarioCtx& c, const char* mark) {
    Look(c, g.view);
    if (g.viewT < 0) g.viewT = c.t;
    c.waitingFor("the view's terrain");
    if (c.t - g.viewT < 3.0 || (!WorldIdle() && c.t - g.viewT < 12.0)) return false;
    const std::string file = OutDir() + "/s" + std::to_string(c.body->seed) + "_" + mark + "_" + kViews[g.view] + ".png";
    Image img = LoadImageFromScreen();
    c.check(std::string("picture ") + mark + " " + kViews[g.view], ExportImage(img, file.c_str()), file);
    UnloadImage(img);
    Facts(kViews[g.view]);
    g.viewT = -1;
    if (++g.view < kViewCount) return false;
    g.view = 0;
    return true;
}

} // namespace

SCENARIO("diag/s0-6504-gate-views") {
    s.tags = { "local" };
    s.world = ScenarioWorld::Planet;
    // RAYLIBGAME_6504_C turns cure C on where the branch has it; without it the variable does nothing
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_6504_C", "1" } };
    s.args = { "--no-hud" };
    s.timeout = 2400.0;
    s.needsRender = true;
    s.record = false;

    s.step("site", 100.0, [](ScenarioCtx& c) {
        g = State{};
        std::filesystem::create_directories(OutDir());
        if (!c.check("a deep lake", PickLake(*c.field, 10.0f, 30.0f, g.dir, g.lake))) { c.fail("no lake"); return true; }
        g.hole = g.dir;
        return true;
    });
    s.step("window", 900.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        // the probe's standing place over the site until the water's window is up
        c.camera(Vector3Scale(g.dir, f.radius + f.elevation(g.dir, 0.0f) + 22.0f), Vector3Scale(g.dir, f.radius), Offset(g.dir, 0.0f, 1.0f, f.radius));
        if (c.frame < 2) g.t0 = c.t;
        const s0world::World* w = s0world::Active();
        c.waitingFor("the window");
        if (!w || !w->view().now || c.t - g.t0 < 15.0 || !WorldIdle()) return false;
        s0world::Wait();
        g.reg = s0source::FitRegion(f, w->view().anchor.up, s0world::kPlanetRegion, s0world::kPlanetRegion);
        if (!c.check("the hole column", s0source::ColumnOf(g.reg, g.dir, f.radius, g.kI, g.kJ))) { c.fail("no column"); return true; }
        g.hole = s0source::ColumnDir(g.reg, g.kI, g.kJ, f.radius);
        int64_t um = 0, bed = 0;
        w->site()->columnWater(g.kI, g.kJ, um, bed);
        g.bed = (double)w->view().floorRadius - f.radius + bed * 1e-6;
        g.level = g.bed + um * 1e-6;
        // the nearest shore: march out in 32 directions to the first ground above the level
        g.shore = 1e9f;
        for (int q = 0; q < 32; ++q)
            for (float r = 2.0f; r < std::min(g.shore, 200.0f); r += 1.0f) {
                const Vector3 d = Offset(g.hole, r * std::cos(q * 0.19634954f), r * std::sin(q * 0.19634954f), f.radius);
                if (f.elevation(d, 0.0f) > g.level) { g.shore = r, g.shoreDir = d; break; }
            }
        std::printf("D6504V seed %u lake %d: hole column (%d,%d), water %.2f m deep over the bed; nearest shore %.0f m\n",
                    c.body->seed, g.lake, g.kI, g.kJ, g.level - g.bed, g.shore);
        g.mark = Tick();
        for (float east : { 0.0f, 4.0f, 8.0f }) Dig(c, 5.0f, east, 3.0f); // the sealed rooms
        return true;
    });
    s.step("sealed", 900.0, [](ScenarioCtx& c) {
        Look(c, 1);
        const s0world::World* w = s0world::Active();
        const int n = Tick() - g.mark;
        c.waitingFor("the sealed rooms");
        if (n < 200 || (n < 800 && w->waitingBlocks() > 0)) return false;
        Facts("sealed, before the roof breaks");
        g.dig = Tick();
        Dig(c, 1.0f, 0.0f, 2.0f); // the roof broken open
        return true;
    });
    for (int k = 0; k < 2; ++k) {
        s.step(std::string("wait ") + kMarkName[k], 900.0, [k](ScenarioCtx& c) {
            Look(c, 1);
            c.waitingFor("ticks after the dig");
            return Tick() - g.dig >= kMarks[k];
        });
        s.step(std::string("views ") + kMarkName[k], 300.0, [k](ScenarioCtx& c) { return Views(c, kMarkName[k]); });
    }
}

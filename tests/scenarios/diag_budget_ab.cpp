// DIAG ONLY (never merged): frame time at GPU job 2270's river, old water (a) / S0 water (b) / S0 without its window
// tiles (c, s0surface::gNoWindowTilesForTest). Window P: the player's view, frames 6..600 after a load (2270's no-call arm).
// Window R: a fixed camera looking down at the river, 600 settled frames.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "profiler.h"
#include "rivers.h"
#include "s0surface.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ctime>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock; // wall-clock: a timing metric
constexpr int kFrames = 600, kSkip = 5;

struct State {
    char leg = 'a';
    Vector3 stand{}, eye{}, look{};
    int frame = 0;
    bool running = false;
    Clock::time_point prev{};
    double prevMain = 0, prevProc = 0, mainMs = 0, procMs = 0;
    std::vector<double> ms;
    s0surface::WindowStats at{};
} S;

double ProcSeconds() {
    timespec t{};
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

void Begin() { S.frame = 0; S.running = true; S.ms.clear(); S.mainMs = S.procMs = 0; }

// One call a frame; true when the window is full (and reported).
bool Measure(ScenarioCtx& c, const char* win) {
    const Clock::time_point now = Clock::now();
    const double main = Profiler_ThreadCpuSeconds(), proc = ProcSeconds();
    if (S.frame == kSkip) { Profiler_Reset(); S.at = s0surface::Window(); }
    if (S.frame > kSkip) {
        S.ms.push_back(std::chrono::duration<double, std::milli>(now - S.prev).count());
        S.mainMs += 1e3 * (main - S.prevMain);
        S.procMs += 1e3 * (proc - S.prevProc);
    }
    S.prev = now; S.prevMain = main; S.prevProc = proc;
    if (++S.frame < kFrames) return false;
    S.running = false;
    std::vector<double> v = S.ms;
    std::sort(v.begin(), v.end());
    double sum = 0;
    for (double x : v) sum += x;
    const double n = (double)v.size();
    printf("DIAGAB SUM leg %c win %s n %zu mean %.3f p50 %.3f p95 %.3f max %.3f cpu_main %.3f cpu_proc %.3f\n", S.leg, win, v.size(), sum / n,
           v[v.size() / 2], v[(v.size() * 95) / 100], v.back(), S.mainMs / n, S.procMs / n);
    const s0surface::WindowStats& w = s0surface::Window();
    const s0world::World* s0 = s0world::Active();
    const long long tick = s0 && s0->view().now ? (long long)s0->view().now->tick : -1;
    const Fluid::Stats f = Fluid::GetStats();
    printf("DIAGAB WATER leg %c win %s only %d enabled %d active %d tick %lld frames %ld tiles %ld uploads %ld missed %ld vertices %zu columns %zu "
           "nodraw %d fluid_bricks %d fluid_awake %d\n", S.leg, win, (int)s0world::Only(), (int)s0world::Enabled(), (int)(s0 != nullptr), tick,
           w.frames - S.at.frames, w.tiles - S.at.tiles, w.uploads - S.at.uploads, w.missed - S.at.missed, w.vertices, w.columns,
           (int)s0surface::gNoWindowTilesForTest, f.bricks, f.activeBricks);
    std::string json = Profiler_SummaryJson();
    std::replace(json.begin(), json.end(), '\n', ' ');
    printf("DIAGAB PROFILE leg %c win %s %s\n", S.leg, win, json.c_str());
    fflush(stdout);
    c.check("frames timed", n > 500);
    return true;
}

void Build(ScenarioDef& s, char leg) {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    const char* on = leg == 'a' ? "0" : "1";
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", on }, { "RAYLIBGAME_WATER_S0", on }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.record = false;
    s.needsRender = true;
    s.timeout = 900.0;
    s.step("stand by a river", 120.0, [leg](ScenarioCtx& c) {
        if (!WorldIdle() || c.t < 1.0) return false;
        S = State{};
        S.leg = leg;
        s0surface::gNoWindowTilesForTest = leg == 'c';
        const float R = c.field->radius;
        const Vector3 at = Vector3Scale(c.spawnDirLocal(), R);
        float best = 1e30f, width = 0;
        Vector3 a{}, b{};
        c.field->rivers()->forEachLink([&](const RiverNetwork::Link& l) {
            const float w = 0.5f * (l.wa + l.wb);
            const Vector3 mid = Vector3Scale(Vector3Add(l.a, l.b), 0.5f);
            const float d = Vector3Distance(mid, at);
            if (l.inLake || w < 4.0f || w > 30.0f || d >= best) return;
            best = d; width = w; a = l.a; b = l.b;
        });
        if (!c.check("a river", best < 1e29f)) return true;
        const Vector3 dir = Vector3Normalize(Vector3Add(a, b));
        S.stand = Vector3Scale(dir, R + c.field->elevation(dir) + 6.0f);
        const Vector3 along = Vector3Normalize(Vector3Subtract(b, a));
        const float ground = R + c.field->elevation(dir);
        S.look = Vector3Scale(dir, ground);
        S.eye = Vector3Add(Vector3Scale(dir, ground + 10.0f), Vector3Scale(along, -18.0f));
        printf("DIAGAB spot leg %c river %.0f m from spawn, width %.1f m\n", leg, best, width);
        player.placeAt(c.world, *c.body, c.body->toWorld(S.stand));
        return true;
    });
    s.step("the window settles", 900.0, [](ScenarioCtx& c) {
        c.waitingForWall("the water at the river");
        if (S.leg == 'a') return c.t >= 20.0 && WorldIdle();
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 400 && WorldIdle();
    });
    s.step("save", 300.0, [](ScenarioCtx& c) {
        c.check("save", SaveWorld(c.world));
        return true;
    });
    s.step("load", 300.0, [](ScenarioCtx& c) {
        if (!c.check("load", LoadWorldSave(c.world), LastLoadError())) return true;
        Begin();
        return true;
    });
    s.step("window P", 900.0, [](ScenarioCtx& c) {
        c.waitingForWall("the timed window");
        if (!Measure(c, "P")) return false;
        return true;
    });
    s.step("shot P", 60.0, [](ScenarioCtx& c) { c.shot("p", 100.0); return true; });
    s.step("river view", 900.0, [](ScenarioCtx& c) {
        c.waitingForWall("the river view to settle");
        c.camera(S.eye, S.look, Vector3Normalize(S.look));
        if (c.t < 10.0 || (!WorldIdle() && c.t < 60.0)) return false;
        Begin();
        return true;
    });
    s.step("window R", 900.0, [](ScenarioCtx& c) {
        c.waitingForWall("the timed window");
        c.camera(S.eye, S.look, Vector3Normalize(S.look));
        return Measure(c, "R");
    });
    s.step("shot R", 60.0, [](ScenarioCtx& c) {
        c.camera(S.eye, S.look, Vector3Normalize(S.look));
        c.shot("r", 100.0);
        s0surface::gNoWindowTilesForTest = false;
        return true;
    });
}

} // namespace

SCENARIO("diag/ab-a") { Build(s, 'a'); }
SCENARIO("diag/ab-b") { Build(s, 'b'); }
SCENARIO("diag/ab-c") { Build(s, 'c'); }

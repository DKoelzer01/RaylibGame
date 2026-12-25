// DIAG ONLY (#5991, never merged): frame times with and without the far S0 calls while a window runs elsewhere.
// Blocks of 120 frames take turns: 0 no far calls; 1 far calls right after s0world::Frame submitted its step (worst case);
// 2 far calls from the scenario step; 3 only s0world::Wait() after Frame (how long the step in flight runs);
// 4 far calls where the game's pumps make them (the first sim step's Waterworks_Update; farming is just before it).
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "rivers.h"
#include "s0world.h"
#include "s0spot.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock; // wall-clock: a timing metric
double Ms(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); }

constexpr int kBlock = 120, kBlocks = 100, kModes = 5;
std::string Load() {
    std::ifstream f("/proc/loadavg");
    std::string s;
    std::getline(f, s);
    return s;
}

struct State {
    Planetoid* body = nullptr;
    Vector3 stand{}, far{}, far2{};
    int frame = -1;
    bool prevValid = false;
    int prevMode = 0;
    Clock::time_point prev;
    std::vector<double> frameMs[5], callMs[5], oneMs[5]; // Take, underwater, pressure, standing, valid
    double callThisFrame = 0.0;
    int64_t got = 0;
    int beyond = 0, calls = 0, wet = 0;
    int rebuilt = 0;
    bool called = false;
    int gameSpot = 0;
} S;

int Mode(int frame) { return (frame / kBlock) % kModes; }

double FarCalls() {
    Planetoid& b = *S.body;
    Clock::time_point t[6];
    t[0] = Clock::now();
    const int64_t got = s0world::Take(b, S.far, 2.5f, 20000, 991);
    t[1] = Clock::now();
    const bool under = IsUnderwaterAt(b, S.far);
    t[2] = Clock::now();
    const float press = Fluid::PressureAt(b, S.far);
    t[3] = Clock::now();
    const bool standing = Fluid::StandingWaterNear(b, S.far, 2.0f);
    t[4] = Clock::now();
    const bool valid = Fluid::GeneratedWaterValid(b.id, S.far);
    t[5] = Clock::now();
    for (int k = 0; k < 5; ++k) S.oneMs[k].push_back(Ms(t[k], t[k + 1]));
    if (got != s0spot::kNotS0) S.got += got;
    S.wet += under || standing || valid || press > 0;
    S.beyond += s0world::NoWindow(b, S.far);
    ++S.calls;
    return Ms(t[0], t[5]);
}

void BeforePumps() {
    if (S.prevValid && S.prevMode == 4 && !S.called) {
        S.callThisFrame = FarCalls();
        S.called = true;
        ++S.gameSpot;
    }
}

void AfterS0() {
    const Clock::time_point now = Clock::now();
    if (S.prevValid) {
        S.frameMs[S.prevMode].push_back(Ms(S.prev, now));
        S.callMs[S.prevMode].push_back(S.callThisFrame);
    }
    S.callThisFrame = 0.0;
    S.called = false;
    if (++S.frame >= kBlock * kBlocks) { S.prevValid = false; gDiagAfterS0 = nullptr; gDiagBeforePumps = nullptr; return; }
    S.prev = now;
    S.prevValid = true;
    S.prevMode = Mode(S.frame);
    if (S.prevMode == 1) S.callThisFrame = FarCalls();
    if (S.prevMode == 3) {
        const Clock::time_point a = Clock::now();
        s0world::Wait();
        S.callThisFrame = Ms(a, Clock::now());
    }
}

void Line(ScenarioCtx& c, const char* name, std::vector<double> v) {
    if (v.empty()) return;
    std::sort(v.begin(), v.end());
    double sum = 0;
    for (double x : v) sum += x;
    const int over8 = (int)(v.end() - std::upper_bound(v.begin(), v.end(), 8.0));
    const char* s = TextFormat("DIAGFAR %s: n %zu mean %.3f p50 %.3f p99 %.3f max %.3f over8ms %d", name, v.size(), sum / (double)v.size(),
                               v[v.size() / 2], v[(v.size() * 99) / 100], v.back(), over8);
    printf("%s\n", s);
    fflush(stdout);
    c.note(s);
}

constexpr int kLoads = 6, kAfterFrames = 900;
struct After {
    int phase = -1, frame = 0, firstTake = -1, firstWater = -1;
    bool running = false, prevValid = false, called = false;
    Clock::time_point prev, before;
    double s0ms = 0, callms = 0;
    int64_t got = 0;
    std::vector<double> frames, s0, calls;
} L;

void CallAfter() {
    if (L.called || !(L.phase & 1) || !player.nearest) return;
    L.called = true;
    Planetoid& b = *player.nearest;
    float surf = 0, bed = 0;
    Clock::time_point t[4];
    t[0] = Clock::now();
    const int64_t got = s0world::Take(b, S.far2, 2.5f, 20000, 991);
    t[1] = Clock::now();
    const bool known = s0world::FarLevel(b, S.far2, surf, bed);
    t[2] = Clock::now();
    const bool standing = Fluid::StandingWaterNear(b, S.far2, 2.0f);
    t[3] = Clock::now();
    (void)standing;
    for (int k = 0; k < 3; ++k) L.calls.push_back(Ms(t[k], t[k + 1]));
    L.callms = Ms(t[0], t[3]);
    if (L.frame < 3 || Ms(t[0], t[3]) > 1.0 || (got > 0 && L.firstTake < 0))
        printf("DIAGFAR load %d frame %d: take %.3f level %.3f standing %.3f ms, got %lld, known %d surf-nan %d\n", L.phase, L.frame, Ms(t[0], t[1]), Ms(t[1], t[2]), Ms(t[2], t[3]),
               (long long)got, (int)known, (int)std::isnan(surf));
    if (got > 0 && got != s0spot::kNotS0) { L.got += got; if (L.firstTake < 0) L.firstTake = L.frame; }
    if (known && !std::isnan(surf) && L.firstWater < 0) L.firstWater = L.frame;
}
void BeforePumpsAfter() { if (L.running) CallAfter(); }
void BeforeS0After() { L.before = Clock::now(); }
void AfterS0After() {
    if (!L.running) return;
    const Clock::time_point now = Clock::now();
    const double frameS0 = Ms(L.before, now);
    CallAfter(); // (a frame without a sim step)
    if (L.prevValid && L.frame > 5) { // (the first ones span the load)
        L.frames.push_back(Ms(L.prev, now));
        L.s0.push_back(frameS0 + L.callms);
    }
    L.prev = now; L.prevValid = true; L.called = false; L.callms = 0;
    if (++L.frame >= kAfterFrames) L.running = false;
}
void Report(ScenarioCtx& c) {
    const char* kind = (L.phase & 1) ? "calls" : "none";
    Line(c, TextFormat("after-load %d %s frame", L.phase, kind), L.frames);
    Line(c, TextFormat("after-load %d %s s0main", L.phase, kind), L.s0);
    Line(c, TextFormat("after-load %d %s farcall", L.phase, kind), L.calls);
    printf("DIAGFAR after-load %d %s: first take at frame %d, first water read at frame %d, taken %lld um, load %s\n", L.phase, kind,
           L.firstTake, L.firstWater, (long long)L.got, Load().c_str());
    fflush(stdout);
}

} // namespace

SCENARIO("diag/far-calls") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.record = false;
    s.needsRender = true;
    s.timeout = 2400.0;
    s.step("stand by a river", 120.0, [](ScenarioCtx& c) {
        if (!WorldIdle() || c.t < 1.0) return false;
        S = State{};
        S.body = c.body;
        const float R = c.field->radius;
        const Vector3 at = Vector3Scale(c.spawnDirLocal(), R);
        float best = 1e30f;
        Vector3 dir{};
        c.field->rivers()->forEachLink([&](const RiverNetwork::Link& l) {
            const float w = 0.5f * (l.wa + l.wb);
            const Vector3 mid = Vector3Scale(Vector3Add(l.a, l.b), 0.5f);
            const float d = Vector3Distance(mid, at);
            if (l.inLake || w < 4.0f || w > 30.0f || d >= best) return;
            best = d;
            dir = Vector3Normalize(mid);
        });
        if (!c.check("a river", best < 1e29f)) return true;
        S.stand = Vector3Scale(dir, R + c.field->elevation(dir) + 6.0f);
        // the far pump: a river 180..400 m from the player, beyond the window, in the same region
        const Vector3 here = Vector3Scale(dir, R);
        float pick = 1e30f, width = 0.0f;
        Vector3 farDir{};
        c.field->rivers()->forEachLink([&](const RiverNetwork::Link& l) {
            const Vector3 mid = Vector3Scale(Vector3Add(l.a, l.b), 0.5f);
            const float d = Vector3Distance(mid, here), w = 0.5f * (l.wa + l.wb);
            if (w < 3.0f || d < 180.0f || d > 400.0f || d >= pick) return;
            pick = d;
            width = w;
            farDir = Vector3Normalize(mid);
        });
        if (!c.check("a far river", pick < 1e29f)) return true;
        S.far = Vector3Scale(farDir, R + c.field->elevation(farDir) + 0.5f);
        c.note(TextFormat("DIAGFAR window river %.0f m from spawn; far pump %.0f m from it, river width %.1f m", best, pick, width));
        printf("DIAGFAR far pump %.0f m from the player, river width %.1f m\n", pick, width);
        // a second one nothing draws from before the loads, 40 m and more from the first: water to see arrive
        float pick2 = 1e30f;
        c.field->rivers()->forEachLink([&](const RiverNetwork::Link& l) {
            const Vector3 mid = Vector3Scale(Vector3Add(l.a, l.b), 0.5f);
            const float d = Vector3Distance(mid, here), w = 0.5f * (l.wa + l.wb);
            if (w < 3.0f || d < 180.0f || d > 500.0f || d >= pick2 || Vector3Distance(mid, Vector3Scale(farDir, R)) < 40.0f) return;
            pick2 = d;
            const Vector3 dir2 = Vector3Normalize(mid);
            S.far2 = Vector3Scale(dir2, R + c.field->elevation(dir2) + 0.5f);
        });
        if (!c.check("a second far river", pick2 < 1e29f)) return true;
        printf("DIAGFAR second far point %.0f m from the player, %.0f m from the first\n", pick2, Vector3Distance(S.far2, S.far));
        player.placeAt(c.world, *c.body, c.body->toWorld(S.stand));
        return true;
    });
    s.step("the window settles", 900.0, [](ScenarioCtx& c) {
        c.waitingForWall("the S0 window at the river");
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 400 && WorldIdle();
    });
    s.step("measure", 900.0, [](ScenarioCtx& c) {
        c.waitingForWall("the frames");
        if (S.frame < 0 && !gDiagAfterS0) { gDiagAfterS0 = AfterS0; gDiagBeforePumps = BeforePumps; printf("DIAGFAR load at start: %s\n", Load().c_str()); return false; }
        if (gDiagAfterS0) {
            if (S.frame >= 0 && S.prevMode == 2) S.callThisFrame = FarCalls();
            return false;
        }
        const char* names[5] = { "off", "calls-after-submit", "calls-in-step", "wait-only", "calls-at-pumps" };
        printf("DIAGFAR load at end: %s\n", Load().c_str());
        if (const s0world::World* w = s0world::Active()) printf("DIAGFAR water behind %llu, frames with a game-spot call %d\n", (unsigned long long)w->behind(), S.gameSpot);
        for (int m = 0; m < kModes; ++m) {
            Line(c, TextFormat("frame %s", names[m]), S.frameMs[m]);
            if (m) Line(c, TextFormat("callsms %s", names[m]), S.callMs[m]);
        }
        const char* one[5] = { "take", "underwater", "pressure", "standing", "valid" };
        for (int k = 0; k < 5; ++k) Line(c, TextFormat("one %s", one[k]), S.oneMs[k]);
        printf("DIAGFAR calls %d, beyond-window %d, saw water %d, taken %lld um\n", S.calls, S.beyond, S.wet, (long long)S.got);
        c.check("calls were beyond the window", S.beyond == S.calls, TextFormat("%d of %d", S.beyond, S.calls));
        return true;
    });
    s.step("save", 300.0, [](ScenarioCtx& c) {
        c.check("save", SaveWorld(c.world));
        L = After{};
        return true;
    });
    // (#5991) loads in turns: without far calls (even) and with them from the first frame (odd)
    s.step("after loads", 1500.0, [](ScenarioCtx& c) {
        c.waitingForWall("the frames after the loads");
        if (L.running) return false;
        if (L.phase >= 0) Report(c);
        if (++L.phase >= kLoads) { gDiagAfterS0 = gDiagBeforePumps = gDiagBeforeS0 = nullptr; return true; }
        if (!c.check("load", LoadWorldSave(c.world), LastLoadError())) return true;
        L.frame = 0; L.prevValid = false; L.running = true;
        L.frames.clear(); L.s0.clear(); L.calls.clear();
        L.firstTake = L.firstWater = -1; L.got = 0;
        gDiagBeforeS0 = BeforeS0After; gDiagAfterS0 = AfterS0After; gDiagBeforePumps = BeforePumpsAfter;
        return false;
    });
}

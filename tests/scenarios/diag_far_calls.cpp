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
    Vector3 stand{}, far{};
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

} // namespace

SCENARIO("diag/far-calls") {
    s.tags = { "diag" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.record = false;
    s.needsRender = true;
    s.timeout = 1500.0;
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
    s.step("first far call after a load", 300.0, [](ScenarioCtx& c) {
        if (!c.check("save", SaveWorld(c.world))) return true;
        if (!c.check("load", LoadWorldSave(c.world), LastLoadError())) return true;
        return true;
    });
    s.step("first far calls", 60.0, [](ScenarioCtx& c) {
        S.body = c.body; // the load made new bodies
        float surf = 0, bed = 0;
        for (int k = 0; k < 3; ++k) {
            const Clock::time_point a = Clock::now();
            s0world::Frame(S.body, S.stand, 0.0); // restores the saved regions, starts the build
            const Clock::time_point b = Clock::now();
            const bool known = s0world::FarLevel(*S.body, S.far, surf, bed);
            const Clock::time_point d = Clock::now();
            printf("DIAGFAR after-load call %d: Frame %.3f ms, FarLevel %.3f ms, known %d\n", k, Ms(a, b), Ms(b, d), (int)known);
        }
        fflush(stdout);
        return true;
    });
}

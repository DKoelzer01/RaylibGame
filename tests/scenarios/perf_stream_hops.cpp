// perf/stream-hops (#5913): fast travel over new ground. 20 jumps, each at least 3 km past the last to ground never built
// before; per jump the wall time until the ground round the player is drawn at level 0, and until the world is idle (all
// wanted terrain built and uploaded). Mean and worst over the jumps, and the GPU density cost. Run both with
// --scenario tag:stream-hops: at 60 FPS (a capped player) and at 120 FPS (no spare frame time: the GPU ms budget holds).
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include "terraingpu.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
constexpr int kHops = 20;
constexpr float kHop = 3000.0f, kEye = 2.0f, kGiveUp = 40.0f; // m, m, wall s

struct State {
    std::vector<Vector3> dirs; Vector3 axis{};
    int hop = 0; long frames = 0; double start = -1.0, nearT = -1.0;
    std::vector<double> nearReady, idle; int gaveUp = 0; long long blocks0 = 0;
} S;

// Level 0 drawn (fading nodes left out) at 25 points 2 m under the eye, 8 m apart.
bool NearReady(const Planetoid& p, Vector3 eye, Vector3 up) {
    const Vector3 ground = Vector3Subtract(eye, Vector3Scale(up, kEye));
    const Vector3 a = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 b = Vector3CrossProduct(up, a);
    for (int i = -2; i <= 2; ++i)
        for (int k = -2; k <= 2; ++k) {
            const Vector3 q = Vector3Add(ground, Vector3Add(Vector3Scale(a, 8.0f * i), Vector3Scale(b, 8.0f * k)));
            bool found = false;
            for (const Chunk* ch : p.drawList) {
                if (ch->fadeOut || ch->key.level != 0) continue;
                const Vector3 lo = ch->key.origin();
                const float s = ch->key.size();
                if (q.x >= lo.x && q.y >= lo.y && q.z >= lo.z && q.x < lo.x + s && q.y < lo.y + s && q.z < lo.z + s) { found = true; break; }
            }
            if (!found) return false;
        }
    return true;
}

double Mean(const std::vector<double>& v) { double s = 0.0; for (double x : v) s += x; return v.empty() ? 0.0 : s / v.size(); }
double Worst(const std::vector<double>& v) { return v.empty() ? 0.0 : *std::max_element(v.begin(), v.end()); }

void Define(ScenarioDef& s, const char* fps) {
    s.tags = { "perf", "terrain", "stream-hops" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--fps", fps, "--preload", "300" };
    s.record = false; // the wall clock is what a player waits
    s.timeout = 900.0;

    s.step("settle", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        S = State{};
        const float R = c.field->radius;
        const Vector3 home = c.spawnDirLocal();
        S.axis = Vector3Normalize(Vector3CrossProduct(home, fabsf(home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        // Places along a great circle from the start, kHop apart, over land only (both arms get the same: CPU heights).
        for (int i = 2; (int)S.dirs.size() < kHops && i * kHop < 2.0f * PI * R - 2.0f * kHop; ++i) {
            const Vector3 d = Vector3RotateByAxisAngle(home, S.axis, i * kHop / R);
            if (c.field->elevation(d) > 3.0f) S.dirs.push_back(d);
        }
        S.blocks0 = TerrainGpu_Stats().blocks;
        c.note(TextFormat("%d places, planet radius %.0f m", (int)S.dirs.size(), R));
        return true;
    });
    s.step("hops", 900.0, [](ScenarioCtx& c) {
        c.waitingForWall("the terrain after each jump");
        if (S.hop >= (int)S.dirs.size()) return true;
        const float R = c.field->radius;
        const Vector3 up = S.dirs[S.hop];
        const Vector3 eye = Vector3Scale(up, R + c.field->elevation(up) + kEye);
        const Vector3 ahead = Vector3Normalize(Vector3RotateByAxisAngle(up, S.axis, 60.0f / R));
        c.camera(eye, Vector3Scale(ahead, R + c.field->elevation(ahead) + kEye), up);
        if (S.start < 0.0) { S.start = c.wall; S.frames = 0; S.nearT = -1.0; return false; } // wall-clock: the metric
        const double t = c.wall - S.start; // wall-clock: the metric
        ++S.frames;
        if (S.nearT < 0.0 && NearReady(*c.body, eye, up)) S.nearT = t;
        const bool idle = S.frames > 5 && WorldIdle();
        const bool gaveUp = t > kGiveUp;
        if (!gaveUp && !(idle && S.nearT >= 0.0)) return false;
        if (gaveUp) ++S.gaveUp;
        S.nearReady.push_back(S.nearT >= 0.0 ? S.nearT : kGiveUp);
        S.idle.push_back(idle ? t : kGiveUp);
        c.note(TextFormat("hop %d: near ready %.3f s, all built %.3f s, %ld frames%s", S.hop, S.nearReady.back(), S.idle.back(), S.frames, gaveUp ? " GAVE UP" : ""));
        ++S.hop; S.start = -1.0;
        return false;
    });
    s.step("report", 5.0, [](ScenarioCtx& c) {
        const TerrainGpuStats ts = TerrainGpu_Stats();
        const WorldStats& ws = GetWorldStats();
        c.metric("near ground ready after a jump, mean", Mean(S.nearReady), "s");
        c.metric("near ground ready after a jump, worst", Worst(S.nearReady), "s");
        c.metric("all wanted terrain built after a jump, mean", Mean(S.idle), "s");
        c.metric("all wanted terrain built after a jump, worst", Worst(S.idle), "s");
        c.note(TextFormat("RESULT hops %d (gave up %d): near ready mean %.3f worst %.3f s; all built mean %.3f worst %.3f s", S.hop, S.gaveUp,
                          Mean(S.nearReady), Worst(S.nearReady), Mean(S.idle), Worst(S.idle)));
        c.note(TextFormat("RESULT terrain gpu: %lld blocks on GPU in the hops (%lld total), GPU %.3f ms a block (frame budget now %.1f ms); chunk build avg %.2f ms (sampling %.2f ms)",
                          ts.blocks - S.blocks0, ts.blocks, ts.gpuMsPerBlock, ts.budgetMs, ws.avgBuildMs, ws.avgSampleMs));
        c.gt("GPU density blocks in the hops", (double)(ts.blocks - S.blocks0), 1000.0);
        c.eq("jumps done", S.hop, kHops);
        return true;
    });
}
}

SCENARIO("perf/stream-hops") { Define(s, "60"); }

SCENARIO("perf/stream-hops-120") { Define(s, "120"); }

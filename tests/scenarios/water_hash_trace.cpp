// water/hash-trace (#333 step 0): a scripted dig, pour and dam break on the sandbox body. The CPU fluid kernel runs in
// lockstep, and Fluid::StateHash is printed every 40 sim steps after the break so two runs can be diffed line by line.
#include "scenario.h"
#include "fluid.h"
#include "world.h"
#include <raymath.h>
#include <cstdio>

namespace {
struct State {
    Vector3 home{}, ax{}, ay{};
    float r0 = 0.0f;
    float poured = 0.0f;
    double nextPour = 0.0;
    int k = 0;
    long long base = 0;
    int traceNext = 40;
    int lines = 0;
    Vector3 pt(float x, float y, float h) const { // x along the channel, y across, h over the ground (m), body-local
        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(home, r0), Vector3Add(Vector3Scale(ax, x), Vector3Scale(ay, y))));
        return Vector3Scale(d, r0 + h);
    }
    TerrainEdit box(float x0, float x1) const { // the channel's cut from x0 to x1, up through the air (#693)
        TerrainEdit e{};
        e.center = pt(0.5f * (x0 + x1), 0.0f, 0.25f);
        e.carve = true; e.box = true; e.half = { 0.5f * (x1 - x0), 2.0f, 2.75f };
        e.ax = ax; e.ay = ay; e.az = Vector3Normalize(e.center);
        e.radius = Vector3Length(e.half);
        return e;
    }
} S;
}

SCENARIO("water/hash-trace") {
    s.tags = { "fluid", "water", "determinism" };
    s.world = ScenarioWorld::Sandbox;
    s.seed = 42;
    s.timeout = 120.0;
    s.env = { { "FLUID_CPU", "1" }, { "RAYLIBGAME_FLUID_LOCKSTEP", "1" }, { "RAYLIBGAME_CPU_LOD", "0" }, { "RAYLIBGAME_CPU_FAR", "0" } };
    s.step("dig", 60.0, [](ScenarioCtx& c) {
        if (c.T < 2.0) {
            c.waitingFor("2 s of play");
            return false;
        }
        S.home = c.field->findSpawnDir(c.body->seed);
        S.ax = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 })); S.ay = Vector3CrossProduct(S.ax, S.home);
        S.r0 = c.field->radius + c.field->elevation(S.home);
        std::vector<TerrainEdit> cut = { S.box(-10.0f, 0.0f), S.box(2.0f, 30.0f) };
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        c.note("HASHTRACE every 40 steps after the break");
        return true;
    });
    s.step("fill", 90.0, [](ScenarioCtx& c) {
        if (c.t < 4.0) return false;
        if (c.t >= S.nextPour) {
            S.nextPour = c.t + 0.1;
            const float x = -9.0f + 1.0f * (float)(S.k % 8);
            const float y = (S.k / 8) % 2 ? 1.0f : -1.0f;
            ++S.k;
            S.poured += Fluid::Pour(*c.body, S.pt(x, y, -2.3f), 0.25f);
        }
        return S.poured >= 40.0f || S.k >= 200;
    });
    s.step("break", 10.0, [](ScenarioCtx& c) {
        std::vector<TerrainEdit> cut = { S.box(-0.2f, 2.2f) };
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        S.base = Fluid::GetStats().steps;
        printf("scenario: HASHTRACE 0 %016llx\n", (unsigned long long)Fluid::StateHash());
        c.cue();
        return true;
    });
    s.step("trace", 90.0, [](ScenarioCtx& c) {
        const long long n = Fluid::GetStats().steps - S.base;
        if (n >= S.traceNext && S.traceNext <= 720) {
            printf("scenario: HASHTRACE %lld %016llx\n", n, (unsigned long long)Fluid::StateHash());
            ++S.lines;
            S.traceNext += 40;
        }
        if (n < 740) {
            c.waitingFor("740 steps after the break");
            return false;
        }
        c.check("18 HASHTRACE lines printed", S.lines == 18);
        return true;
    });
}

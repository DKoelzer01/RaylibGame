// water/ssr-cost: the gpu:water pass and the whole frame time for two no-water-in-sight views, each held for a few
// hundred frames after a warm-up (an inland view facing inland from the land side of the nearest shore, and a view
// inside a cave chamber). Report only: no threshold checks on timings, and no performance claim. S0 stays off: no
// s.env is set here (the default kNewWorldS0 is off and RAYLIBGAME_WATER_S0 is unset), so this measures the water
// pass as shipped without the S0 change.
#include "perf_budget.h"
#include "profiler.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
struct St {
    BudgetFrames inlandFrames, caveFrames;
    bool shoreFound = false, caveFound = false;
    Vector3 sea{}, up{}, caveAt{};
} S;

void InlandView(ScenarioCtx& c) {
    const float R = c.field->radius;
    const Vector3 up = Vector3Normalize(S.up);
    const Vector3 out = Vector3Normalize(Vector3Subtract(S.sea, S.up));
    const Vector3 eye = Vector3Scale(up, R + std::max(0.0f, c.field->elevation(up)) + 1.7f);
    c.camera(eye, Vector3Add(eye, Vector3Scale(out, -20.0f)), up);
}

// The eye 3 m over the chamber's centre, looking sideways (as caves/chamber-view).
void CaveView(ScenarioCtx& c) {
    const Vector3 up = Vector3Normalize(S.caveAt);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 eye = Vector3Add(S.caveAt, Vector3Scale(up, 3.0f));
    c.camera(eye, Vector3Add(eye, Vector3Scale(side, 20.0f)), up);
}

// The chunks hasWaterToDraw's mesh branch counts: above 0 the resolve is not skipped, whatever the camera sees.
double WaterChunks(const ScenarioCtx& c) {
    return (double)std::count_if(c.body->drawList.begin(), c.body->drawList.end(),
        [](const Chunk* ch) { return ch->waterMesh.vaoId != 0 && !ch->fadeOut; });
}
}

SCENARIO("water/ssr-cost") {
    s.tags = { "water", "perf" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.record = false;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("find the nearest shore", 1.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
        const float R = c.field->radius;
        float best = 1e30f;
        for (int k = 0; k < 16; ++k) {
            const float a = 6.2831853f * k / 16.0f;
            const Vector3 dirT = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            Vector3 prev = home;
            for (float d = 10.0f; d < 4000.0f && d < best; d += 10.0f) {
                const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(home, R), Vector3Scale(dirT, d)));
                if (c.field->elevation(dd) < -0.5f) { best = d; S.shoreFound = true; S.up = prev; S.sea = dd; break; }
                prev = dd;
            }
        }
        if (!c.check("a sea shore within 4 km of the start", S.shoreFound)) c.fail("no shore");
        return true;
    });
    s.step("inland warm-up", 10.0, [](ScenarioCtx& c) {
        if (!S.shoreFound) return true;
        InlandView(c);
        c.waitingFor("5 s and an idle world");
        return c.t > 5.0 && WorldIdle();
    });
    s.step("inland measure", 10.0, [](ScenarioCtx& c) {
        if (!S.shoreFound) return true;
        if (c.t < 0.02) Profiler_Reset(); // the zone means below cover the timed window only
        InlandView(c);
        S.inlandFrames.frame();
        c.waitingFor("5 s of the timed window");
        if (c.t <= 5.0) return false;
        S.inlandFrames.report(c);
        c.metric("inland water chunks in the draw list", WaterChunks(c), "chunks");
        c.metric("inland gpu:water mean", std::max(0.0, Profiler_ZoneMeanMs("gpu:water")), "ms");
        c.metric("inland gpu:water max", std::max(0.0, Profiler_ZoneMaxMs("gpu:water")), "ms");
        return true;
    });
    s.step("find a cave chamber", 5.0, [](ScenarioCtx& c) {
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        Vector3 at{}, outward{};
        S.caveFound = c.field->nearestCaveMouth(home, 5000.0f, at, outward, 3);
        if (S.caveFound) S.caveAt = at;
        if (!c.check("a cave chamber within 5 km of the start", S.caveFound)) c.fail("no cave chamber");
        return true;
    });
    s.step("cave warm-up", 10.0, [](ScenarioCtx& c) {
        if (!S.caveFound) return true;
        CaveView(c);
        c.waitingFor("5 s and an idle world");
        return c.t > 5.0 && WorldIdle();
    });
    s.step("cave measure", 10.0, [](ScenarioCtx& c) {
        if (!S.caveFound) return true;
        if (c.t < 0.02) Profiler_Reset(); // the zone means below cover the timed window only
        CaveView(c);
        S.caveFrames.frame();
        c.waitingFor("5 s of the timed window");
        if (c.t <= 5.0) return false;
        S.caveFrames.report(c);
        c.metric("cave water chunks in the draw list", WaterChunks(c), "chunks");
        c.metric("cave gpu:water mean", std::max(0.0, Profiler_ZoneMeanMs("gpu:water")), "ms");
        c.metric("cave gpu:water max", std::max(0.0, Profiler_ZoneMaxMs("gpu:water")), "ms");
        return true;
    });
}

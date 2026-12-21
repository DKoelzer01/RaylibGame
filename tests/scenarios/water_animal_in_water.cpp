// water/animal-in-water (#4839): a shallow basin poured full at the spawn direction, one thornback at its waterline
// edge and the camera 3 m out across the waterline. The opaque flushes (instances, art models) now run before the SSR
// copy and the water pass, so the test reads Scene::opaqueFlushBeforeWater on every rendered frame and the animals'
// drawn count from the last Animals_Draw3D. RAYLIBGAME_FLUID_NOEVAP=1: the poured water stays while it runs.
#include "scenario.h"
#include "fluid.h"
#include "animals.h"
#include "headless.h"
#include "terrainjournal.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <vector>

namespace {
struct State {
    Vector3 home{}, right{}, fwd{}, edge{};
    float bed = 0.0f;
    bool poured = false;
} S;
const float kBasinR = 1.25f; // ~2.5 m across
// A point kBasinR-scale metres off the spawn direction: u out along right, v along fwd.
Vector3 Basin(float u, float v, float R) {
    return Vector3Scale(Vector3Normalize(Vector3Add(S.home, Vector3Add(Vector3Scale(S.right, u / R), Vector3Scale(S.fwd, v / R)))), R);
}
// The eye 3 m out across the waterline (toward the basin's near rim), looking back over the edge.
void View(ScenarioCtx& c) {
    const float R = c.field->radius;
    const Vector3 eyeDir = Basin(-kBasinR - 3.0f, 0.0f, R);
    const Vector3 target = Basin(-kBasinR + 0.6f, 0.0f, R);
    c.camera(Vector3Scale(eyeDir, R + std::max(0.0f, c.field->elevation(eyeDir)) + 1.2f),
             Vector3Scale(target, R + S.bed + 0.3f), S.home);
}
}
SCENARIO("water/animal-in-water") {
    s.world = ScenarioWorld::Planet;
    s.tags = { "water" };
    s.expectNoClip = true;
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } };

    s.step("dig a basin and pour it", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const float R = c.field->radius;
        S.home = c.field->findSpawnDir(c.body->seed);
        S.right = Vector3Normalize(Vector3CrossProduct(S.home, fabsf(S.home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.fwd = Vector3CrossProduct(S.home, S.right);
        S.bed = c.field->elevation(S.home);
        // One shallow basin: ~0.6 m deep at its middle, ~2.5 m across (a 1.25 m sphere of dig per point).
        std::vector<TerrainEdit> edits;
        for (float u = -kBasinR; u <= kBasinR + 1e-4f; u += 0.5f)
            for (float v = -kBasinR; v <= kBasinR + 1e-4f; v += 0.5f) {
                if (u * u + v * v > kBasinR * kBasinR) continue;
                const float d = sqrtf(u * u + v * v);
                const float depth = 0.6f * (1.0f - d / kBasinR); // the bowl: 0.6 m in the middle, nothing at the rim
                edits.push_back({ Vector3Scale(Basin(u, v, R), R + S.bed - 0.6f + depth), 1.25f, -1.0f, true });
            }
        ApplyTerrainEdits(*c.body, edits.data(), edits.size(), EditCause::Test);
        // ~4 m^3 over the basin's floor (0.3 m of water over its ~2.5 m across floor: ~4.9 m^3).
        Fluid::Pour(*c.body, Vector3Scale(Basin(0.0f, 0.0f, R), R + S.bed - 0.6f + 0.3f), 4.0f);
        S.poured = true;
        return true;
    });

    s.step("a thornback at the waterline", 40.0, [](ScenarioCtx& c) {
        View(c); // the camera stands still: the checks read the counters of one fixed view
        if (!S.poured) return false;
        c.waitingFor("the water settled, the animal spawned and drawn");
        const float R = c.field->radius;
        if (S.edge.x == 0.0f && S.edge.y == 0.0f && S.edge.z == 0.0f) {
            // The waterline edge: the basin rim, wet within a metre of it once the pour has landed.
            for (int k = 0; k < 16; ++k) {
                const float a = 2.0f * PI * k / 16.0f;
                const Vector3 d = Basin(kBasinR * cosf(a), kBasinR * sinf(a), R);
                if (Fluid::Wet(*c.body, Vector3Scale(d, R + S.bed - 0.6f + 0.2f))) { S.edge = d; break; }
            }
            if (S.edge.x == 0.0f && S.edge.y == 0.0f && S.edge.z == 0.0f) {
                if (c.t > 20.0) { c.fail("no wet waterline edge after 20 s of fluid"); return true; }
                return false;
            }
            Animals_SetNaturalSpawns(false); // only this one animal: the drawn count is its own
            Animals_Spawn(c.world, *c.body, "thornback", Vector3Scale(S.edge, R + S.bed - 0.6f + 0.1f), 1, false, 0.5f);
        }
        // The pool is wet near the animal (a dry pool would read the shore, not the waterline).
        if (Fluid::StandingWaterNear(*c.body, Vector3Scale(S.edge, R + S.bed), 6.0f))
            c.check("pool wet near the animal", Fluid::AnyWaterNear(*c.body, Vector3Scale(S.edge, R + S.bed), 4.0f));
        if (!NoRender()) { // the two counters below are draw counters: nothing to read with the drawing skipped
            c.check("flush-before-water", c.world.opaqueFlushBeforeWater);
            c.check("animal-in-view", Animals_DrawnCount() >= 1);
        }
        return c.t > 10.0;
    });
}

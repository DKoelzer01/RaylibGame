// water/animal-in-water (#4839): a shallow bowl poured full in the sandbox, one thornback at its waterline and the camera
// low on the rim looking across it. The opaque world drawing (animals, machines, avatars, instances, art models) runs
// before the SSR copy and the depth-writing water pass, so the water does not hide what stands in it. Scene::opaqueDrawn
// counts the creatures drawn so far in a frame; Scene::opaqueDrawnBeforeWater is its value where the water begins: 0
// when the animals are drawn after the water (the old order), at least 1 now. RAYLIBGAME_FLUID_NOEVAP=1: the water stays.
#include "scenario.h"
#include "fluid.h"
#include "animals.h"
#include "headless.h"
#include "player.h"
#include "terrainjournal.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }; // up: from the body's centre; out: along the ground
    bool poured = false, spawned = false;
    float animalAt = 0.0f; // metres out where the animal stands
    Vector3 at(float along, float depth) const { return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Scale(up, -depth)); }
} S;
// The bowl (as water/height-surface): a ball of 4 m centred 2.8 m under the ground, 12 m out: 1.2 m deep, 5.7 m across.
constexpr float kBowlAt = 12.0f, kBowlR = 4.0f, kBowlUnder = 2.8f;
void View(ScenarioCtx& c) { c.camera(S.at(kBowlAt - 8.0f, -1.2f), S.at(S.spawned ? S.animalAt : kBowlAt - 3.0f, 0.3f), S.up); }
}
SCENARIO("water/animal-in-water") {
    s.world = ScenarioWorld::Sandbox;
    s.tags = { "water" };
    s.needsRender = true; // the counters below are draw counters
    s.args = { "--day" };
    s.timeout = 180.0;
    s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } };

    s.step("carve a bowl", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        TerrainEdit cut{ S.at(kBowlAt, -kBowlUnder), kBowlR, -1.0f, true };
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        return true;
    });
    s.step("pour the bowl", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the bowl built (an idle world)");
        View(c);
        if (c.t < 1.0 || !WorldIdle()) return false;
        Fluid::Pour(*c.body, S.at(kBowlAt, 0.8f), 3.0f);
        S.poured = true;
        return true;
    });
    s.step("a thornback at the waterline", 60.0, [](ScenarioCtx& c) {
        View(c); // the camera stands still: the checks read the counters of one fixed view
        c.waitingFor("the water settled at the rim, the animal spawned and drawn");
        if (!S.spawned) {
            if (c.t < 4.0) return false;
            // The waterline: the first spot walking in from the rim with standing water 0.3 m under the ground.
            for (float u = 8.5f; u <= kBowlAt; u += 0.25f)
                if (Fluid::AnyWaterNear(*c.body, S.at(u, 0.3f), 0.25f)) { S.animalAt = u; break; }
            if (S.animalAt == 0.0f) {
                if (c.t > 40.0) { c.fail("no water at the bowl's rim after 40 s of fluid"); return true; }
                return false;
            }
            Animals_SetNaturalSpawns(false); // only this one animal: the drawn count is its own
            Animals_Spawn(c.world, *c.body, "thornback", S.at(S.animalAt, -0.3f), 1, false, 0.5f);
            S.spawned = true;
            return false;
        }
        c.check("pool wet near the animal", Fluid::AnyWaterNear(*c.body, S.at(S.animalAt, 0.3f), 3.0f));
        if (!NoRender()) {
            c.check("animal-in-view", Animals_DrawnCount() >= 1);
            c.check("animal drawn before the water pass", c.world.opaqueDrawnBeforeWater >= 1);
        }
        return c.t > 14.0;
    });
}

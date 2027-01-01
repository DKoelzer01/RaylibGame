// water/animal-in-water (#4839): a shallow bowl poured full in the sandbox, one woolback just outside its rim and the camera
// low on the rim looking across it. The opaque world drawing (animals, machines, avatars, instances, art models) runs
// before the SSR copy and the depth-writing water pass, so the water does not hide what stands in it. Scene::opaqueDrawn
// counts the creatures drawn so far in a frame; Scene::opaqueDrawnBeforeWater is its value where the water begins: 0
// when the animals are drawn after the water (the old order), at least 1 now. RAYLIBGAME_FLUID_NOEVAP=1: the water stays.
#include "scenario.h"
#include "fluid.h"
#include "animals.h"
#include "headless.h"
#include "player.h"
#include "s0_water_helper.h"
#include "s0surface.h"
#include "terrainjournal.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }; // up: from the body's centre; out: along the ground
    bool poured = false, spawned = false, seenInView = false, seenBeforeWater = false;
    float animalAt = 0.0f; // metres out where the animal stands
    Vector3 at(float along, float depth) const { return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Scale(up, -depth)); }
} S;
// The bowl (as water/height-surface): a ball of 4 m centred 2.8 m under the ground, 12 m out: 1.2 m deep, 5.7 m across.
constexpr float kBowlAt = 12.0f, kBowlR = 4.0f, kBowlUnder = 2.8f;
void View(ScenarioCtx& c) { c.camera(S.at(kBowlAt - 8.0f, -1.2f), S.at(S.spawned ? S.animalAt : kBowlAt - 3.0f, 0.3f), S.up); }
}
SCENARIO("water/animal-in-water") {
    s.world = ScenarioWorld::Sandbox;
    s.tags = { "fluid", "water" };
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
    s.step("a woolback beside the water", 60.0, [](ScenarioCtx& c) {
        View(c); // the camera stands still: the checks read the counters of one fixed view
        c.waitingFor("the water settled, the animal spawned and drawn");
        if (!S.spawned) {
            if (c.t < 4.0) return false;
            // Just outside the rim (the bowl's ground circle starts ~9.1 m out), on the planet's ground as visual/art-woolback does.
            S.animalAt = 8.0f;
            const Vector3 dir = Vector3Normalize(S.at(S.animalAt, 0.0f));
            const Vector3 start = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
            Animals_SetNaturalSpawns(false); // only this one animal: the drawn count is its own
            Animals_Spawn(c.world, *c.body, "woolback", start, 1, false, 0.01f);
            if (Animals_Nearest(start, 3.0f) < 0) { c.fail("no woolback spawned"); return true; }
            S.spawned = true;
            return false;
        }
        // The animal wanders: latch what a frame showed, judge at the end.
        if (!NoRender()) {
            S.seenInView |= Animals_DrawnCount() >= 1;
            S.seenBeforeWater |= c.world.opaqueDrawnBeforeWater >= 1;
        }
        if (c.t <= 10.0) return false;
        c.check("pool wet in the bowl", Fluid::AnyWaterNear(*c.body, S.at(kBowlAt, 0.3f), 3.0f));
        if (!NoRender()) {
            c.check("animal-in-view", S.seenInView);
            c.check("animal drawn before the water pass", S.seenBeforeWater);
        }
        return true;
    });
}

// water/animal-in-water-s0 (#5854): the same claim with "S0 only", on a planet (S0 owns no sandbox body). The bowl is dug
// into the planet's ground, the camera and the woolback are placed as above, relative to the ground at the bowl's centre.
// Animals read only generated water (#6267), so nothing here asks the woolback to react to what was poured.
namespace {
constexpr float kPourM3 = 3.0f, kProbeDepth = 0.8f;
float s0Arrived = 0.0f;
constexpr float kNearBowlM = 5.0f; // the animal counts as in view only this close to the bowl's centre (it spawns 4 m out)
long s0Frames = 0, s0Tiles = 0;    // the S0 window's draw counters (window-wide) when the fixed view's watch began
// Body-local point of the planet's generated ground under p.
Vector3 GroundUnder(ScenarioCtx& c, Vector3 p) {
    const Vector3 dir = Vector3Normalize(p);
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// Wet at the bowl's centre, or a failure message: an unanswered read is never taken as dry.
bool S0WetAtCentre(ScenarioCtx& c, const char* name) {
    const Vector3 probe = S.at(kBowlAt, kProbeDepth);
    s0spot::Sample smp;
    if (!s0world::Query(*c.body, probe, smp)) {
        c.fail(TextFormat("%s: nothing answers at the bowl centre", name));
        return false;
    }
    c.note(TextFormat("%s: bed %.3f m, surface %.3f m, probe %.3f m", name, smp.bedM, smp.surfM, smp.heightM));
    return c.check(name, smp.underwater);
}
}
SCENARIO("water/animal-in-water-s0") {
    s.world = ScenarioWorld::Planet;
    s.tags = { "fluid", "water" };
    s.needsRender = true; // the counters below are draw counters
    s.args = { "--day" };
    s.timeout = 300.0;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };

    s.step("carve a bowl", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        s0Arrived = 0.0f;
        c.check("S0 only is on", s0world::Only() && s0world::Enabled());
        const Vector3 here = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(here);
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        // S.at(kBowlAt, 0) is the ground at the bowl's centre.
        const Vector3 centre = GroundUnder(c, Vector3Add(here, Vector3Scale(S.out, kBowlAt)));
        S.feet = Vector3Subtract(centre, Vector3Scale(S.out, kBowlAt));
        for (float along : { 4.0f, 8.0f, 9.0f, 15.0f })
            c.note(TextFormat("ground at %.0f m out: %+.3f m from the bowl centre's", along,
                              Vector3Length(GroundUnder(c, S.at(along, 0.0f))) - Vector3Length(centre)));
        TerrainEdit cut{ S.at(kBowlAt, -kBowlUnder), kBowlR, -1.0f, true };
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        return true;
    });
    s.step("pour the bowl", 90.0, [](ScenarioCtx& c) {
        View(c); // the S0 window follows the camera
        if (c.t < 3.0 || !WorldIdle()) { c.waitingFor("the bowl built (an idle world)"); return false; }
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now || w->view().now->tick < 40) {
            c.waitingFor("the S0 window over the bowl");
            if (c.clock > 60.0) { c.fail("no S0 window over the bowl"); return true; }
            return false;
        }
        // A dry window answers nothing, so pour first. S0 may take less than asked: pour the rest on later frames.
        const float got = s0water::Pour(*c.body, S.at(kBowlAt, kProbeDepth), kPourM3 - s0Arrived);
        if (got > 0.0f) s0Arrived += got;
        if (kPourM3 - s0Arrived > 0.001f) {
            c.waitingFor("the whole pour accepted");
            if (c.clock > 60.0) {
                c.fail(TextFormat("pour incomplete: %.4f of %.1f m^3 arrived, last answer %.4f", s0Arrived, kPourM3, got));
                return true;
            }
            return false;
        }
        S.poured = true;
        c.note(TextFormat("RESULT poured %.4f m^3", s0Arrived));
        return true;
    });
    s.step("the pour fills the bowl", 60.0, [](ScenarioCtx& c) {
        View(c);
        if (c.t < 4.0) return false;
        const s0water::WetAnswer wet = s0water::WetState(*c.body, S.at(kBowlAt, kProbeDepth));
        if (wet != s0water::WetAnswer::Wet && c.clock < 40.0) {
            c.waitingFor("the bowl's centre to answer wet");
            return false;
        }
        S0WetAtCentre(c, "the pour fills the carved bowl");
        return true;
    });
    s.step("a woolback beside the water", 60.0, [](ScenarioCtx& c) {
        View(c); // the camera stands still: the checks read the counters of one fixed view
        c.waitingFor("the animal spawned and drawn");
        if (!S.spawned) {
            S.animalAt = 8.0f; // just outside the rim
            const Vector3 start = GroundUnder(c, S.at(S.animalAt, 0.0f));
            Animals_SetNaturalSpawns(false);
            Animals_Reset(); // a planet has its own herds: the drawn count is this animal's
            Animals_Spawn(c.world, *c.body, "woolback", start, 1, false, 0.01f);
            if (Animals_Nearest(start, 3.0f) < 0) { c.fail("no woolback spawned"); return true; }
            c.check("only the one animal", Animals_Count() == 1, std::to_string(Animals_Count()));
            S.spawned = true;
            s0Frames = s0surface::Window().frames;
            s0Tiles = s0surface::Window().tiles;
            return false;
        }
        // The animal wanders: latch what a frame showed, judge at the end.
        if (!NoRender()) {
            const bool near = Animals_Nearest(S.at(kBowlAt, 0.0f), kNearBowlM) >= 0;
            S.seenInView |= near && Animals_DrawnCount() >= 1;
            S.seenBeforeWater |= c.world.opaqueDrawnBeforeWater >= 1;
        }
        if (c.t <= 6.0) return false;
        S0WetAtCentre(c, "pool wet in the bowl");
        if (!NoRender()) {
            const s0surface::WindowStats& st = s0surface::Window();
            c.check("the S0 water pass drew during the view",
                    st.frames > s0Frames && st.tiles > s0Tiles && st.columns > 0,
                    TextFormat("%ld frames, %ld tiles, %zu columns", st.frames - s0Frames, st.tiles - s0Tiles, st.columns));
            c.check("animal-in-view", S.seenInView);
            c.check("animal drawn before the water pass", S.seenBeforeWater);
        }
        return true;
    });
}

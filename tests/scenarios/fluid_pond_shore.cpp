// fluid/pond-shore (#3420): a shallow pond of simulated water at rest on natural-looking ground, its shore in view from 3-6 m, for captures: the
// 15 cm skin that hid a sleeping brick's thin water is gone (#3420), so the shore (the water's edge on the bowl's wall) must read as a clean
// edge, not the grid of spikes a drained pond left (#360). A 3 m ball centred 2.4 m over the sandbox's flat ground is carved out of it (a
// bowl about 0.6 m deep and 3.6 m across), 1.5 m^3 is poured in, and from 20 s the camera circles it at 3, 4.5 and 6 m. Checked only that
// the water stays in the bowl; the shore is judged on the capture.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
struct State { Vector3 centre{}, up{}, out{}, side{}; } S;

// A camera `dist` m out from the pond's centre at `angle` (0: dist m from the pond centre toward the player), half that high, looking at the pond.
void Look(ScenarioCtx& c, float dist, float angle) {
    const Vector3 eye = Vector3Add(S.centre,
        Vector3Add(Vector3Scale(S.side, dist * sinf(angle)),
            Vector3Add(Vector3Scale(S.out, -dist * cosf(angle)), Vector3Scale(S.up, 0.5f * dist))));
    c.camera(eye, Vector3Add(S.centre, Vector3Scale(S.up, -0.2f)), S.up);
}
}

SCENARIO("fluid/pond-shore") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.expectNoClip = true; // (#3457) the camera must stay out of the terrain for the whole run
    s.timeout = 150.0;
    s.step("carve a bowl", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(feet); // radial: up at the spawn (body-local +y is not up, #3457)
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.side = Vector3CrossProduct(S.up, S.out);
        S.centre = Vector3Add(feet, Vector3Scale(S.out, 8.0f)); // 8 m from the feet along an arbitrary ground tangent
        TerrainEdit cut{ Vector3Add(S.centre, Vector3Scale(S.up, 2.4f)), 3.0f, -1.0f, true }; // the ball's centre over the ground: a bowl 0.6 m deep
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        return true;
    });
    s.step("pour into it", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the bowl built (an idle world)");
        Look(c, 4.5f, 0.0f);
        if (c.t < 1.0 || !WorldIdle()) return false;
        Fluid::Pour(*c.body, Vector3Add(S.centre, Vector3Scale(S.up, -0.3f)), 1.5f);
        return true;
    });
    s.step("rest, then look at the shore from 3, 4.5 and 6 m", 90.0, [](ScenarioCtx& c) {
        const float dist = c.t < 28.0 ? 4.5f : c.t < 36.0 ? 3.0f : c.t < 44.0 ? 6.0f : 4.5f;
        const float angle = c.t < 20.0 ? 0.0f : 0.05f * (float)(c.t - 20.0) - 0.9f; // a slow sweep of about +-0.9 rad over the view
        Look(c, dist, angle);
        if (c.t >= 20.0 && c.t < 20.1) c.cue();
        if (c.t < 56.0) return false;
        const float inBowl = Fluid::FluidAt(*c.body, Vector3Add(S.centre, Vector3Scale(S.up, -0.6f)), 3.0f, 0);
        const float all = Fluid::FluidAt(*c.body, S.centre, 8.0f, 0);
        c.note(TextFormat("after 56 s: %.2f m^3 in the bowl, %.2f within 8 m", inBowl, all));
        c.gt("most of the pour rests in the bowl (m^3)", inBowl, 1.0);
        return true;
    });
}

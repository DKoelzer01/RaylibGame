// fluid/pour-pit (#2005): water poured into a freshly carved pit should pool in the pit, not on the rim. A 2.2 m ball is
// carved into the sandbox's flat ground (a shovel's dig, as water/shore-dig does), the world settles, then 3 m^3 is poured
// 1.2 m down inside it. After 20 s the water within the pit's footprint stands below the rim (the ground level) and almost
// all of it is inside the pit: the rest of the ring (1.1 to 4 m out) holds little.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <vector>

namespace {
struct State { Vector3 centre{}; Vector3 up{ 0, 1, 0 }; double v0 = 0.0; } S;
}

SCENARIO("fluid/pour-pit") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.step("carve a pit", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        S.centre = Vector3Add(feet, { 0.0f, 0.0f, 6.0f }); // 6 m ahead on the flat ground (body-local +y is up)
        TerrainEdit cut{ Vector3Add(S.centre, { 0.0f, -1.6f, 0.0f }), 2.2f, -1.0f, true };
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        c.cue();
        return true;
    });
    s.step("pour into it", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the pit built (an idle world)");
        c.camera(Vector3Add(S.centre, { 0.0f, 5.0f, -4.0f }), S.centre, S.up);
        if (c.t < 1.0 || !WorldIdle()) return false;
        S.v0 = Fluid::GetStats().volume;
        Fluid::Pour(*c.body, Vector3Add(S.centre, { 1.1f, -1.2f, 0.0f }), 3.0f);
        return true;
    });
    s.step("watch it pool", 40.0, [](ScenarioCtx& c) {
        c.camera(Vector3Add(S.centre, { 0.0f, 5.0f, -4.0f }), S.centre, S.up);
        c.waitingFor("20 s of water");
        if (c.t < 20.0) return false;
        // The pit (a 2.2 m ball centred 1.6 m down) holds the water in its lower half; the rim is the ground ring round its mouth
        // (1.5 m across), sampled in small spheres at 2.2 and 3.5 m out, a hand's width over the ground.
        const float inPit = Fluid::FluidAt(*c.body, Vector3Add(S.centre, { 0.0f, -3.0f, 0.0f }), 2.2f, 0);
        const float all = Fluid::FluidAt(*c.body, S.centre, 5.0f, 0);
        float onRim = 0.0f;
        for (int k = 0; k < 8; ++k)
            for (float r : { 2.2f, 3.5f }) {
                const float a = 0.7853982f * k;
                onRim += Fluid::FluidAt(*c.body, Vector3Add(S.centre, { r * cosf(a), 0.1f, r * sinf(a) }), 0.5f, 0);
            }
        c.note(TextFormat("after 20 s: %.2f m^3 in the pit's lower half, %.2f within 5 m, %.3f on the rim ring", inPit, all, onRim));
        c.metric("water on the rim ring", onRim, "m^3", false);
        c.gt("water in the pit (m^3)", inPit, 2.5);
        c.gt("most of the pour is within 5 m (m^3)", all, 2.5);
        c.lt("little of it pooled on the rim (m^3)", onRim, 0.1);
        return true;
    });
}

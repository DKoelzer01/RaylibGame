// fluid/pour-pit (#2005): water poured into a freshly carved pit should pool in the pit, not on the rim. A 2.2 m ball is
// carved into the sandbox's flat ground (a shovel's dig, as water/shore-dig does), the world settles, then 3 m^3 is poured
// 1.2 m down inside it. After 20 s the water within the pit's footprint stands below the rim (the ground level) and almost
// all of it is inside the pit: the rest of the ring (1.1 to 4 m out) holds little.
//
// "Up" is the direction from the body's centre (the sandbox player stands some 60 km from it; body-local +y is not up), as a
// fluid site takes it (SiteFor). The scene is laid out in that frame.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <vector>

namespace {
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }, side{ 1, 0, 0 }; // up: from the body's centre; out, side: along the ground
    // A point `along` m out from the player on the ground and `depth` m under it.
    Vector3 at(float along, float depth, float aside = 0.0f) const {
        return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Add(Vector3Scale(side, aside), Vector3Scale(up, -depth)));
    }
    double v0 = 0.0;
} S;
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
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.side = Vector3CrossProduct(S.up, S.out);
        TerrainEdit cut{ S.at(6.0f, 1.6f), 2.2f, -1.0f, true }; // ball 1.6 m under the ground, 6 m out
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        c.cue();
        return true;
    });
    s.step("pour into it", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the pit built (an idle world)");
        c.camera(S.at(2.0f, -5.0f), S.at(6.0f, 0.0f), S.up);
        if (c.t < 1.0 || !WorldIdle()) return false;
        S.v0 = Fluid::GetStats().volume;
        Fluid::Pour(*c.body, S.at(6.0f, 1.2f, 1.1f), 3.0f);
        return true;
    });
    s.step("watch it pool", 40.0, [](ScenarioCtx& c) {
        c.camera(S.at(2.0f, -5.0f), S.at(6.0f, 0.0f), S.up);
        c.waitingFor("20 s of water");
        if (c.t < 20.0) return false;
        // The pit (a 2.2 m ball centred 1.6 m down) holds the water in its lower half; the rim is the ground ring round its mouth
        // (1.5 m across), sampled in small spheres at 2.2 and 3.5 m out, a hand's width over the ground.
        const Vector3 mouth = S.at(6.0f, 0.0f);
        const float inPit = Fluid::FluidAt(*c.body, S.at(6.0f, 3.0f), 2.2f, 0);
        const float all = Fluid::FluidAt(*c.body, mouth, 5.0f, 0);
        float onRim = 0.0f;
        for (int k = 0; k < 8; ++k)
            for (float r : { 2.2f, 3.5f }) {
                const float a = 0.7853982f * k;
                onRim += Fluid::FluidAt(*c.body, Vector3Add(Vector3Add(Vector3Add(mouth, Vector3Scale(S.out, r * cosf(a))), Vector3Scale(S.side, r * sinf(a))), Vector3Scale(S.up, 0.1f)), 0.5f, 0);
            }
        c.note(TextFormat("after 20 s: %.2f m^3 in the pit's lower half, %.2f within 5 m, %.3f on the rim ring", inPit, all, onRim));
        c.metric("water on the rim ring", onRim, "m^3", false);
        c.gt("water in the pit (m^3)", inPit, 2.5);
        c.gt("most of the pour is within 5 m (m^3)", all, 2.5);
        c.lt("little of it pooled on the rim (m^3)", onRim, 0.1);
        const float lowest = Vector3DotProduct(Vector3Subtract(S.feet, Vector3Add(S.at(6.0f, 1.6f), Vector3Scale(S.up, -2.2f))), S.up);
        c.gt("the pit's lowest carved point is below the feet along up (m)", (double)lowest, 1.2);
        return true;
    });
}

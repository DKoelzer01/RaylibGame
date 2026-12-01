// caves/mineshaft-view (#1468 step 2): the lost colony's mineshaft at the underground site nearest the start, built at
// once (Structures_TestMineshaft). Checks: the entrance, the drift, the cross-cuts and the stope are open; the chest
// waits for its loot and the torches are placed; the rock round the site's room box still stands. Then a look at it,
// lit by a light at the eye (RAYLIBGAME_CAMERA_LIGHT): from the cave passage at the entrance, down the drift, back
// from the stope, and at the chest. The pictures are kept for a person to judge.
#include "scenario.h"
#include "structures.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
struct State { bool found = false; MineshaftInfo m; } S;
}

SCENARIO("caves/mineshaft-view") {
    s.tags = { "caves", "structures" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_CAMERA_LIGHT", "1" } };
    s.timeout = 400.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("the nearest colony site, built", 60.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        const Vector3 home = f.findSpawnDir(c.body->seed);
        const Vector3 under = Vector3Scale(home, f.radius + f.elevation(home) - 150.0f);
        S.found = Structures_TestMineshaft(*c.body, under, 1200.0f, S.m);
        c.metric("colony sites within 1.2 km", (float)S.m.colony, "");
        c.metric("native sites within 1.2 km (left unbuilt)", (float)S.m.native, "");
        if (!c.check("a colony site within 1.2 km of the start, built", S.found)) { c.fail("no mineshaft"); return true; }
        c.metric("mineshaft distance from under the start (m)", S.m.distance, "m");
        c.metric("mineshaft depth (m)", S.m.depth, "m");
        c.metric("floor under the passage's axis (m)", S.m.floorDrop, "m");
        c.check("the entrance, drift, cross-cuts and stope are open", S.m.openPoints >= 8 && S.m.openAir == S.m.openPoints,
                std::to_string(S.m.openAir) + " of " + std::to_string(S.m.openPoints));
        c.check("two or three cross-cuts", S.m.crossCuts == 2 || S.m.crossCuts == 3, std::to_string(S.m.crossCuts));
        c.check("the chest and the torches are placed", S.m.torches >= 3 && S.m.parts == 1 + S.m.torches,
                std::to_string(S.m.parts) + " parts, " + std::to_string(S.m.torches) + " torches");
        c.check("one chest waits for mine_cache", S.m.chests == 1, std::to_string(S.m.chests));
        c.check("rock round the room box", S.m.rockRound == 5, std::to_string(S.m.rockRound) + " of 5");
        return true;
    });
    s.step("built", 240.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        c.camera(S.m.stope, Vector3Subtract(S.m.stope, Vector3Scale(S.m.dir, 20.0f)), S.m.up);
        c.waitingFor("the mine's terrain built (an idle world)");
        return c.t > 3.0 && WorldIdle();
    });
    for (int k = 0; k < 4; ++k) {
        s.step("look " + std::to_string(k), 4.0, [k](ScenarioCtx& c) {
            if (!S.found) return true;
            if (k == 0 && c.t < 0.05) c.cue();
            const MineshaftInfo& m = S.m;
            // From the passage at the entrance; down the drift from its start; back from the stope; at the chest.
            const Vector3 inPassage = Vector3Subtract(m.anchor, Vector3Scale(m.up, m.floorDrop - 1.6f));
            const Vector3 eye = k == 0 ? Vector3Subtract(inPassage, Vector3Scale(m.side, 1.5f)) : k == 1 ? Vector3Subtract(m.stope, Vector3Scale(m.dir, 18.0f))
                              : k == 2 ? m.stope : Vector3Subtract(m.stope, Vector3Scale(m.dir, 2.5f));
            const Vector3 dir = k == 0 ? Vector3Add(m.dir, Vector3Scale(m.side, 0.15f)) : k == 1 ? m.dir : k == 2 ? Vector3Negate(m.dir) : Vector3Subtract(m.dir, Vector3Scale(m.up, 0.35f));
            c.camera(eye, Vector3Add(eye, Vector3Scale(dir, 20.0f)), m.up);
            if (c.t > 1.5) c.grab("look" + std::to_string(k));
            return c.t > 2.0;
        });
    }
    s.step("done", 1.0, [](ScenarioCtx& c) { c.keepCapture("a colony mineshaft off a cave passage (#1468): for a person to judge"); return true; });
}

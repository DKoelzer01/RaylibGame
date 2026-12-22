// audio/engine-loop-stops (#5257): the looping engine sound stops on every way out, for the ship and the rocket. It reads
// what the game asks of each loop every frame (SpaceSound_EngineAsked), so it needs no audio device; the emitters
// themselves are not exercised. The ship: thrust, release, thrust, leave the seat with thrust still held. The rocket:
// throttle up, engine off, throttle up, the offline pause menu, back to play, then Save & Quit while burning. Each
// "stopped" follows a "playing", so a loop left hanging fails. Rocket seats can only be left on the pad, where the loop
// never starts, so there is no rocket case for that.
#include "scenario.h"
#include "buildtool.h"
#include "inventory.h"
#include "menus.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "rocket.h"
#include "ship.h"
#include "spacesounds.h"
#include "world.h"
#include <raymath.h>

extern int gameState; // main.cpp: 1 play, 2 the pause menu

namespace {
constexpr uint64_t kThrustKey = 1ull << (int)Act::Forward;
constexpr double kHold = 0.5; // s before each look

// A small rocket (engine on four legs, a tank, guidance, cockpit) 14 m from the start, fuelled and boarded.
bool BuildAndBoard(ScenarioCtx& c) {
    Planetoid& p = *c.body;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 }));
    const Vector3 pad = Vector3Normalize(Vector3Add(home, Vector3Scale(t1, 14.0f / c.field->radius)));
    if (!p.plots) p.plots = std::make_unique<PlotSet>();
    Plot* plot = p.plots->plotFor(Vector3Scale(pad, c.field->radius + c.field->elevation(pad)), 0.0f, true);
    bool ok = BuildTool_Place(p, *plot, { PartType::RocketEngine, { 0, 0, 0 }, 0 }, false);
    const Int3 legs[4] = { { -1, 0, -1 }, { 2, 0, -1 }, { -1, 0, 2 }, { 2, 0, 2 } };
    for (const Int3& l : legs) ok &= BuildTool_Place(p, *plot, { PartType::LandingLeg, l, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::FuelTank, { 0, 2, 0 }, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::Guidance, { 0, 4, 0 }, 0 }, false);
    ok &= BuildTool_Place(p, *plot, { PartType::Cockpit, { 0, 5, 0 }, 0 }, false);
    inventory.add("rocket_fuel", 30);
    Rocket_LoadFuel(*plot, 30);
    inventory.add("oxygen_canister", 1);
    Rocket_LoadAir(*plot, 1);
    return ok && Rocket_Board(c.world, p, *plot);
}

// kHold s into the step. Sim time stands still in the pause and main menus: there, wall seconds (the game still runs a
// frame at a time, and asks the loops each frame).
bool Held(ScenarioCtx& c) { return (gameState == 1 ? c.t : c.wall) >= kHold; }

// Then: the craft's loop is (or is not) being asked to play.
bool Expect(ScenarioCtx& c, SpaceEngine engine, bool playing, const char* when) {
    if (!Held(c)) return false;
    const char* craft = engine == SpaceEngine::Ship ? "ship" : "rocket";
    c.check(TextFormat("%s loop %s: %s", craft, playing ? "playing" : "stopped", when),
            SpaceSound_EngineAsked(engine).playing == playing);
    return true;
}
}

SCENARIO("audio/engine-loop-stops") {
    s.tags = { "audio" };
    s.world = ScenarioWorld::Sandbox;
    s.lod = 1.5;
    s.needsWorld = false; // the last step is at the main menu
    s.timeout = 180.0;

    s.step("an idle world", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && c.body && WorldIdle();
    });

    // ---- the ship ----
    s.step("ship: thrust", 30.0, [](ScenarioCtx& c) {
        if (!ship.piloted) {
            const Vector3 up = c.spawnDirWorld();
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0, 0, 1 }));
            ship.parkNear(c.world, Vector3Add((player.position - c.world.renderOrigin).toFloat(), Vector3Scale(side, 30.0f)), up);
            ship.piloted = true;
            gScenarioInput = true;
            gFakeHeld |= kThrustKey;
        }
        return Expect(c, SpaceEngine::Ship, true, "thrust held");
    });
    s.step("ship: engine off", 30.0, [](ScenarioCtx& c) {
        gFakeHeld &= ~kThrustKey;
        return Expect(c, SpaceEngine::Ship, false, "thrust released");
    });
    s.step("ship: thrust again", 30.0, [](ScenarioCtx& c) {
        gFakeHeld |= kThrustKey;
        return Expect(c, SpaceEngine::Ship, true, "thrust held again");
    });
    s.step("ship: leave the seat", 30.0, [](ScenarioCtx& c) {
        ship.piloted = false; // as E does; the key is still held
        if (!Expect(c, SpaceEngine::Ship, false, "left the ship with thrust held")) return false;
        gFakeHeld &= ~kThrustKey;
        gScenarioInput = false;
        return true;
    });

    // ---- the rocket ----
    s.step("rocket: throttle up", 30.0, [](ScenarioCtx& c) {
        static bool boarded = false;
        if (!boarded) {
            boarded = true;
            if (!BuildAndBoard(c)) { c.fail("the rocket wasn't built or boarded"); return true; }
            Rocket_SetThrottle(1.0f); // launches it
            return false;
        }
        return Expect(c, SpaceEngine::Rocket, true, "throttle up");
    });
    s.step("rocket: engine off", 30.0, [](ScenarioCtx& c) {
        Rocket_SetThrottle(0.0f);
        return Expect(c, SpaceEngine::Rocket, false, "throttle zero in flight");
    });
    s.step("rocket: burn again", 30.0, [](ScenarioCtx& c) {
        Rocket_SetThrottle(1.0f);
        return Expect(c, SpaceEngine::Rocket, true, "throttle up again");
    });
    s.step("rocket: pause", 30.0, [](ScenarioCtx& c) {
        gameState = 2;
        c.waitingForWall("the pause menu");
        return Expect(c, SpaceEngine::Rocket, false, "offline pause while burning");
    });
    s.step("rocket: back to play", 30.0, [](ScenarioCtx& c) {
        gameState = 1;
        return Expect(c, SpaceEngine::Rocket, true, "play resumed");
    });
    s.step("save and quit while burning", 30.0, [](ScenarioCtx& c) {
        gameState = 2;
        gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::SaveAndQuit;
        return true;
    });
    s.step("the world is gone", 60.0, [](ScenarioCtx& c) {
        c.waitingForWall("Save & Quit to unload the world");
        if (gameState != 0 || c.body || !Held(c)) return false;
        c.check("rocket loop stopped: world left while burning", !SpaceSound_EngineAsked(SpaceEngine::Rocket).playing);
        c.check("ship loop stopped: world left", !SpaceSound_EngineAsked(SpaceEngine::Ship).playing);
        return true;
    });
}

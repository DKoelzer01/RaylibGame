// visual/art-rocket-flight (#2465): the rocket parts' .glb in flight, close up, to judge jitter at part scale. A small
// rocket (engine on four legs, a fuel tank, the guidance computer, the cockpit) is built 14 m from the start, boarded and
// launched on the ascent autopilot at 1x warp. Once it climbs, the chase camera's field of view narrows to 8 degrees, so
// the ~22 m chase distance frames the stack like a 3 m one. Record with -Every 1 and compare the parts' edges frame to
// frame against each other and the screen: the art pass places each part through the vehicle body's localModel in double
// (machinemodels.cpp SpotModel), so they must hold together and keep still in the chase camera.
// Shot: art_rocket_flight.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "inventory.h"
#include "plots.h"
#include "rocket.h"
#include "buildtool.h"
#include "world.h"
#include <raymath.h>

namespace {
bool built = false;
double launchT = 0.0;
}

SCENARIO("visual/art-rocket-flight") {
    s.tags = { "visual", "art", "local" }; // local: a rocket flight with the renderer
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("an idle world", 90.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T > 1.0 && WorldIdle(); });
    s.step("build, board and launch", 30.0, [](ScenarioCtx& c) {
        if (!built) {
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
            c.check("the rocket is built and boarded", ok && Rocket_Board(c.world, p, *plot));
            built = true;
            Rocket_SetWarp(0);
            Rocket_SetAutopilot(RocketAutopilot::Ascent, 45000.0); // launches it (state Flying)
            return false;
        }
        DVec3 com; Vector3 vel;
        c.waitingFor("the rocket flying");
        if (c.t < 1.0 || !Rocket_TestState(com, vel)) return false;
        launchT = c.T;
        return true;
    });
    s.step("climbing, close up", 30.0, [](ScenarioCtx& c) {
        DVec3 com; Vector3 vel;
        if (!Rocket_TestState(com, vel)) { c.fail("the rocket stopped flying"); return true; }
        c.world.camera.fovy = 8.0f; // bench runs don't reset it from the settings (main.cpp): a zoomed chase camera
        c.waitingFor(TextFormat("4 s of climb (%.1f m/s)", Vector3Length(vel)));
        if (c.T - launchT < 4.0) return false;
        c.check("the parts' models are loaded", art::ArtModelFor("part:rocket_engine") && art::ArtModelFor("part:fuel_tank") &&
                                                  art::ArtModelFor("part:guidance_computer") && art::ArtModelFor("part:cockpit"));
        c.check("the art pass draws in flight", ArtDraw_LastCount() >= 4);
        c.note(TextFormat("speed %.1f m/s at the shot", Vector3Length(vel)));
        c.shot("art_rocket_flight", 100.0);
        return true;
    });
    s.step("keep climbing for the recorder", 20.0, [](ScenarioCtx& c) {
        DVec3 com; Vector3 vel;
        if (!Rocket_TestState(com, vel)) { c.fail("the rocket stopped flying"); return true; }
        c.world.camera.fovy = 8.0f;
        c.waitingFor("10 more s of flight");
        return c.t > 10.0;
    });
}

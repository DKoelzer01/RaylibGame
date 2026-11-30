// visual/art-rocket (#2465): rocket parts drawn by their .glb (models.txt "part:rocket_engine"...). A rocket is the plot
// itself (rocket.cpp), so the same model draws on the pad and in flight. In the sandbox by day: an engine on a pad, seen
// a small stack (engine, fuel tank, guidance computer, cockpit and four landing legs: rocket_test.cpp's layout) from the sun side. Checks: the model loads, the plot mesh leaves its cells out, the art pass draws it.
// Shot: art_rocket.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
const Part engine{ PartType::RocketEngine, { 0, 1, 0 }, 0, 0 }, tank{ PartType::FuelTank, { 0, 3, 0 }, 0, 0 },
           guidance{ PartType::Guidance, { 0, 5, 0 }, 0, 0 }, cockpit{ PartType::Cockpit, { 0, 6, 0 }, 0, 0 }; // stacked
const Int3 legs[4] = { { -1, 0, -1 }, { 2, 0, -1 }, { -1, 0, 2 }, { 2, 0, 2 } }; // one cell each, at the corners, orientation 0
}

SCENARIO("visual/art-rocket") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("an engine", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("engine placed (one cell up: its bell clear of the ground)", plot->place(engine) >= 0);
        c.check("fuel tank placed on it", plot->place(tank) >= 0);
        c.check("guidance computer placed on the tank (one cell)", plot->place(guidance) >= 0);
        c.check("cockpit placed on top", plot->place(cockpit) >= 0);
        bool legsOk = true;
        for (const Int3& l : legs) legsOk &= plot->place({ PartType::LandingLeg, l, 0, 0 }) >= 0;
        c.check("four landing legs placed at the corners", legsOk);
        c.camera(plot->toBody({ -4.6f, 2.2f, -4.6f }), plot->toBody({ 0.5f, 1.5f, 0.5f }), plot->up);
        return true;
    });
    s.step("the model loads and swaps in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:rocket_engine loaded and drawn");
        if (!art::ArtModelFor("part:rocket_engine") || !art::ArtModelFor("part:fuel_tank") || !art::ArtModelFor("part:cockpit") || !art::ArtModelFor("part:guidance_computer") || !art::ArtModelFor("part:landing_leg") || ArtDraw_LastCount() < 8 || c.t < 1.0) return false;
        c.check("the plot mesh skips the engine", gPartArtModel && gPartArtModel(PartType::RocketEngine));
        c.check("the plot mesh skips the fuel tank", gPartArtModel && gPartArtModel(PartType::FuelTank));
        c.check("the plot mesh skips the cockpit", gPartArtModel && gPartArtModel(PartType::Cockpit));
        c.check("the plot mesh skips the guidance computer", gPartArtModel && gPartArtModel(PartType::Guidance));
        c.check("the plot mesh skips the landing legs", gPartArtModel && gPartArtModel(PartType::LandingLeg));
        c.shot("art_rocket", 100.0);
        return true;
    });
}

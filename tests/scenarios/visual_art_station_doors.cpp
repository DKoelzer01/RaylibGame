// visual/art-station-doors (#1275): the station hatch and the airlock door drawn by their .glb models (models.txt
// "part:hatch", "part:airlock") in place of their code boards. Both shut, in a row along the plot's z (cells 0 and 4: their
// boards face +x and -x), and a third, a hatch swung open (Station_ToggleHatch), at cell 8. Sandbox, day.
// Checks: each model loads, the plot mesh leaves their cells out, the art pass draws them. Shots: art_station_doors (from
// +x, the two shut doors), art_station_doors_back (from -x: both faces are mating faces), art_station_door_open.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "buildtool.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
const char* kIds[] = { "part:hatch", "part:airlock" };
}

SCENARIO("visual/art-station-doors") {
    s.tags = { "visual", "art", "space" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a hatch and an airlock door, and a hatch open", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("a hatch placed", BuildTool_Place(*c.body, *plot, { PartType::Hatch, { 0, 0, 0 }, 0, 0 }, false));
        c.check("an airlock door placed", BuildTool_Place(*c.body, *plot, { PartType::Airlock, { 0, 0, 4 }, 0, 0 }, false));
        c.check("a second hatch placed", BuildTool_Place(*c.body, *plot, { PartType::Hatch, { 0, 0, 8 }, 0, 0 }, false));
        c.check("and swung open", Station_ToggleHatch(*plot, plot->partAt({ 0, 0, 8 })) == 1);
        c.camera(plot->toBody({ 3.2f, 1.4f, 1.5f }), plot->toBody({ 0.25f, 0.5f, 1.5f }), plot->up);
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        for (const char* id : kIds)
            if (!art::ArtModelFor(id)) { c.waitingFor(std::string(id) + " to load"); return false; }
        c.waitingFor("both drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 2 || c.t < 1.0) return false;
        c.check("the plot mesh skips part:hatch", gPartArtModel && gPartArtModel(PartType::Hatch));
        c.check("the plot mesh skips part:airlock", gPartArtModel && gPartArtModel(PartType::Airlock));
        c.shot("art_station_doors", 100.0);
        c.camera(plot->toBody({ -2.7f, 1.4f, 1.5f }), plot->toBody({ 0.25f, 0.5f, 1.5f }), plot->up);
        return true;
    });
    s.step("the back faces", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s behind them");
        if (c.t < 0.5) return false;
        c.shot("art_station_doors_back", 100.0);
        c.camera(plot->toBody({ 2.7f, 1.4f, 4.5f }), plot->toBody({ 0.25f, 0.5f, 4.5f }), plot->up);
        return true;
    });
    s.step("the open hatch", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at the open hatch");
        if (c.t < 0.5) return false;
        c.shot("art_station_door_open", 100.0);
        return true;
    });
}

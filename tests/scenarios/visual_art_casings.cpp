// visual/art-casings (#2465): multiblock casings drawn per item (models.txt "part:bronze_casing", "part:steel_casing";
// Part::material picks the item), not per part type. In the sandbox by day: a bronze casing, a steel casing and a
// hatch (no model) in a row, seen from the front. Checks: each casing has its own model, the hatch has none (it stays
// in the plot mesh), the mesher's per-part hook agrees. Shot: art_casings.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "machinemodels.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
const Part bronze{ PartType::MbCasing, { 0, 0, 0 }, 0, 0 }, steel{ PartType::MbCasing, { 1, 0, 0 }, 0, 1 },
           hatch{ PartType::MbHatch, { 2, 0, 0 }, 0, 0 };
}

SCENARIO("visual/art-casings") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("two casings and a hatch", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("items", std::string(PartItem(bronze)) == "bronze_casing" && std::string(PartItem(steel)) == "steel_casing", PartItem(steel));
        for (const Part& q : { bronze, steel, hatch }) c.check("placed", plot->place(q) >= 0);
        c.camera(plot->toBody({ 0.75f, 1.2f, 2.0f }), plot->toBody({ 0.75f, 0.25f, 0.25f }), plot->up);
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:bronze_casing and part:steel_casing loaded and drawn");
        if (!art::ArtModelFor("part:bronze_casing") || !art::ArtModelFor("part:steel_casing") || ArtDraw_LastCount() < 2 || c.t < 1.0) return false;
        c.check("the bronze casing has its model", Machines_PartHasArt(bronze));
        c.check("the steel casing has its model", Machines_PartHasArt(steel));
        c.check("the hatch has none (code box)", !Machines_PartHasArt(hatch));
        c.check("the mesher skips both casings", gPartArtModelOf && gPartArtModelOf(bronze) && gPartArtModelOf(steel));
        c.check("the mesher keeps the hatch", gPartArtModelOf && !gPartArtModelOf(hatch));
        c.gt("art instances drawn", ArtDraw_LastCount(), 1.5);
        c.shot("art_casings", 100.0);
        return true;
    });
}

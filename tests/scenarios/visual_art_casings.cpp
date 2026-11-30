// visual/art-casings (#2465): multiblock parts drawn per item (models.txt "part:<item>"; Part::material picks the item
// from multiblocks.txt's lists), not per part type. In the sandbox by day, in a row seen from the front (their fittings
// face +z): a bronze and a steel casing, then every hatch item, then a controller (no model yet: the control). Checks:
// each part's item, each modelled item has its own model, the controller stays in the plot mesh, the mesher's per-part
// hook agrees. Shot: art_casings.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "machinemodels.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <vector>

namespace {
Plot* plot = nullptr;
const Part bronze{ PartType::MbCasing, { 0, 0, 0 }, 0, 0 }, steel{ PartType::MbCasing, { 1, 0, 0 }, 0, 1 };
const char* const kHatches[] = { "fluid_in_hatch", "fluid_out_hatch", "item_in_hatch", "item_out_hatch", "lv_energy_hatch" };
std::vector<Part> hatches; // one per hatch item, in multiblocks.txt's order
Part control{ PartType::MbController, { 0, 0, 0 }, 0, 0 };
}

SCENARIO("visual/art-casings") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("casings, hatches and a controller", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("casing items", std::string(PartItem(bronze)) == "bronze_casing" && std::string(PartItem(steel)) == "steel_casing", PartItem(steel));
        hatches.clear();
        for (int m = 0; m < 5; ++m) {
            hatches.push_back({ PartType::MbHatch, { 2 + m, 0, 0 }, 0, (uint8_t)m });
            c.check("hatch item", std::string(PartItem(hatches.back())) == kHatches[m], PartItem(hatches.back()));
        }
        control.origin = { 7, 0, 0 };
        for (const Part& q : { bronze, steel, control }) c.check("placed", plot->place(q) >= 0);
        for (const Part& q : hatches) c.check("hatch placed", plot->place(q) >= 0);
        c.camera(plot->toBody({ 2.0f, 1.6f, 3.4f }), plot->toBody({ 2.0f, 0.25f, 0.25f }), plot->up);
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the casing and hatch models loaded and drawn");
        if (!art::ArtModelFor("part:bronze_casing") || !art::ArtModelFor("part:steel_casing") || ArtDraw_LastCount() < 7 || c.t < 1.0) return false;
        for (const char* h : kHatches) if (!art::ArtModelFor(std::string("part:") + h)) return false;
        c.check("the bronze casing has its model", Machines_PartHasArt(bronze));
        c.check("the steel casing has its model", Machines_PartHasArt(steel));
        for (const Part& q : hatches) c.check("the hatch has its own model", Machines_PartHasArt(q), PartItem(q));
        c.check("the controller has none yet (code box)", !Machines_PartHasArt(control));
        bool skip = gPartArtModelOf && gPartArtModelOf(bronze) && gPartArtModelOf(steel);
        for (const Part& q : hatches) skip = skip && gPartArtModelOf(q);
        c.check("the mesher skips the casings and hatches", skip);
        c.check("the mesher keeps the controller", gPartArtModelOf && !gPartArtModelOf(control));
        c.shot("art_casings", 100.0);
        return true;
    });
}

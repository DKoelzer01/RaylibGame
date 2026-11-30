// visual/art-casings (#2465): multiblock parts drawn per item (models.txt "part:<item>"; Part::material picks the item
// from multiblocks.txt's lists), not per part type. In the sandbox by day, in a row seen from the front (their fittings
// face +z): a bronze and a steel casing, every hatch item, every controller item, then a plain cube (no model: the
// control). Checks: each part's item, each has its own model, the cube stays in the plot mesh, the mesher's per-part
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
struct Fitting { PartType type; int material; const char* item; };
const Fitting kFittings[] = { // multiblocks.txt's hatch and controller lists, in order
    { PartType::MbCasing, 0, "bronze_casing" }, { PartType::MbCasing, 1, "steel_casing" },
    { PartType::MbHatch, 0, "fluid_in_hatch" }, { PartType::MbHatch, 1, "fluid_out_hatch" },
    { PartType::MbHatch, 2, "item_in_hatch" }, { PartType::MbHatch, 3, "item_out_hatch" },
    { PartType::MbHatch, 4, "lv_energy_hatch" },
    { PartType::MbController, 0, "large_tank_controller" }, { PartType::MbController, 1, "coke_oven_battery_controller" },
    { PartType::MbController, 2, "large_macerator_controller" }, { PartType::MbController, 3, "large_boiler_controller" },
};
std::vector<Part> parts; // one per entry of kFittings, in a row along +x
const Part control{ PartType::Cube, { 11, 0, 0 }, 0, 0 };
}

SCENARIO("visual/art-casings") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("casings, hatches, controllers and a cube", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        parts.clear();
        int x = 0;
        for (const Fitting& f : kFittings) {
            parts.push_back({ f.type, { x++, 0, 0 }, 0, (uint8_t)f.material });
            c.check("item", std::string(PartItem(parts.back())) == f.item, PartItem(parts.back()));
            c.check("placed", plot->place(parts.back()) >= 0);
        }
        c.check("the cube placed", plot->place(control) >= 0);
        c.camera(plot->toBody({ 2.8f, 1.9f, 4.4f }), plot->toBody({ 2.8f, 0.25f, 0.25f }), plot->up);
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("every casing, hatch and controller model loaded and drawn");
        for (const Fitting& f : kFittings) if (!art::ArtModelFor(std::string("part:") + f.item)) return false;
        if (ArtDraw_LastCount() < (int)parts.size() || c.t < 1.0) return false;
        bool skip = gPartArtModelOf != nullptr;
        for (const Part& q : parts) {
            c.check("has its own model", Machines_PartHasArt(q), PartItem(q));
            skip = skip && gPartArtModelOf(q);
        }
        c.check("the cube has none (plot mesh)", !Machines_PartHasArt(control));
        c.check("the mesher skips every multiblock part", skip);
        c.check("the mesher keeps the cube", gPartArtModelOf && !gPartArtModelOf(control));
        c.shot("art_casings", 100.0);
        c.camera(plot->toBody({ 4.4f, 0.9f, 1.9f }), plot->toBody({ 4.4f, 0.25f, 0.25f }), plot->up); // the controllers up close
        return true;
    });
    s.step("the controllers up close", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s for the camera");
        if (c.t < 0.5) return false;
        c.shot("art_controllers", 100.0);
        return true;
    });
}

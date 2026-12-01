// visual/art-small-parts (#2672 batch F): small parts drawn by their .glb models (models.txt "part:<id>") in place of their
// code boxes: the hand pump (its intake pipe still code-drawn through the lid), the water outlet, a lever up and a pulled one
// (material 1 draws part:lever_pulled), the pressure plate and the gas vent. In the sandbox by day, in a row along plot x
// (cells 0, 3, 5, 7, 9, 11: 0 to 5.5 m), placed straight into the plot (no build rules: a pump needs no water here), seen from +z.
// Checks: each model loads, the plot mesh leaves their cells out, the art pass draws all six in the first view.
// Then, at x 16, the gate's three states (material 0 fence gate, 1 vault door, 2 portcullis; the dungeon ones two high).
// Shots: art_small_parts (the row), art_small_parts_close (the levers, the plate and the vent, close), art_small_parts_gates.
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
const char* const kIds[] = { "part:hand_pump", "part:water_outlet", "part:lever", "part:lever_pulled", "part:pressure_plate", "part:gas_vent" };
const PartType kTypes[] = { PartType::HandPump, PartType::Outlet, PartType::Lever, PartType::PressurePlate, PartType::GasVent };
}

SCENARIO("visual/art-small-parts") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a hand pump, an outlet, two levers, a plate and a vent", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("hand pump placed", plot->place(Part{ PartType::HandPump, { 0, 0, 0 }, 0, 0 }) >= 0);
        c.check("outlet placed", plot->place(Part{ PartType::Outlet, { 3, 0, 0 }, 0, 0 }) >= 0);
        c.check("lever placed", plot->place(Part{ PartType::Lever, { 5, 0, 0 }, 0, 0 }) >= 0);
        c.check("pulled lever placed", plot->place(Part{ PartType::Lever, { 7, 0, 0 }, 0, 1 }) >= 0);
        c.check("pressure plate placed", plot->place(Part{ PartType::PressurePlate, { 9, 0, 0 }, 0, 0 }) >= 0);
        c.check("gas vent placed", plot->place(Part{ PartType::GasVent, { 11, 0, 0 }, 0, 0 }) >= 0);
        c.camera(plot->toBody({ 2.9f, 2.6f, 6.0f }), plot->toBody({ 2.9f, 0.3f, 0.25f }), plot->up); // (plot +x shows on the left)
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        for (const char* id : kIds)
            if (!art::ArtModelFor(id)) { c.waitingFor(std::string(id) + " to load"); return false; }
        c.waitingFor("all six drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 6 || c.t < 1.0) return false;
        for (PartType t : kTypes)
            c.check(std::string("the plot mesh skips ") + PartName(t), gPartArtModel && gPartArtModel(t));
        c.gt("art instances in the first view", ArtDraw_LastCount(), 5.5);
        c.shot("art_small_parts", 100.0);
        c.camera(plot->toBody({ 3.6f, 1.1f, 2.2f }), plot->toBody({ 3.6f, 0.05f, 0.25f }), plot->up); // cells 5-11: x 2.5 to 5.75 m
        return true;
    });
    s.step("the levers, the plate and the vent close", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s close");
        if (c.t < 0.5) return false;
        c.shot("art_small_parts_close", 100.0);
        // (the gates, their boards facing x: a fence gate, a vault door and a portcullis two high as a dungeon doorway, at
        // cell x 16 (8.25 m), z cells 0, 3, 6 (0 to 4 m); seen from -x, clear of the row above)
        c.check("fence gate placed", plot->place(Part{ PartType::Gate, { 16, 0, 0 }, 0, 0 }) >= 0);
        for (int y : { 0, 2 }) {
            c.check("vault door placed", plot->place(Part{ PartType::Gate, { 16, y, 3 }, 0, 1 }) >= 0);
            c.check("portcullis placed", plot->place(Part{ PartType::Gate, { 16, y, 6 }, 0, 2 }) >= 0);
        }
        c.camera(plot->toBody({ 3.2f, 1.7f, 2.0f }), plot->toBody({ 8.25f, 0.9f, 2.0f }), plot->up);
        return true;
    });
    s.step("the gates: fence gate, vault door, portcullis", 5.0, [](ScenarioCtx& c) {
        for (const char* id : { "part:gate", "part:gate_vault", "part:gate_portcullis" })
            if (!art::ArtModelFor(id)) { c.waitingFor(std::string(id) + " to load"); return false; }
        c.waitingFor("the five gates drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 5 || c.t < 0.5) return false;
        c.check("the plot mesh skips the gates", gPartArtModelOf && gPartArtModelOf(Part{ PartType::Gate, { 16, 0, 0 }, 0, 0 })
                                                 && gPartArtModelOf(Part{ PartType::Gate, { 16, 0, 3 }, 0, 1 }) && gPartArtModelOf(Part{ PartType::Gate, { 16, 0, 6 }, 0, 2 }));
        c.shot("art_small_parts_gates", 100.0);
        return true;
    });
}

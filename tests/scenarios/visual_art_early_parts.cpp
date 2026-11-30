// visual/art-early-parts (#2672 batch B): early-game parts drawn by their .glb models (models.txt "part:<item>") in place of
// their code boxes: the campfire, electric furnace, kiln, chest, cauldron, distillery, bed, fence, ladder, snare and millstone.
// In the sandbox by day, in a row 1.5 m apart (cells 0, 3, ... 30 along x: 0 to 15 m), seen from the front (+z), above.
// Checks: each model loads, the plot mesh leaves their cells out, the art pass draws each view's (culled: 4, 3, 4).
// Shots: art_early_parts (the first four), art_early_parts2 (the cauldron, distillery, bed), art_early_parts3 (fence, ladder, snare, millstone).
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
struct Piece { PartType type; const char* id; };
const Piece kPieces[] = { { PartType::Campfire, "part:campfire" }, { PartType::Furnace, "part:electric_furnace" },
                          { PartType::Kiln, "part:kiln" }, { PartType::Chest, "part:chest" }, { PartType::Cauldron, "part:cauldron" },
                          { PartType::Distillery, "part:distillery" }, { PartType::Bed, "part:bed" }, { PartType::Fence, "part:fence" },
                          { PartType::Ladder, "part:ladder" }, { PartType::Snare, "part:snare" }, { PartType::Millstone, "part:millstone" } };
}

SCENARIO("visual/art-early-parts") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a campfire, a furnace, a kiln and a chest", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        int x = 0;
        for (const Piece& pc : kPieces) {
            c.check(std::string(pc.id) + " placed", BuildTool_Place(*c.body, *plot, { pc.type, { x, 0, 0 }, 0, 0 }, false));
            x += 3;
        }
        c.camera(plot->toBody({ 2.0f, 2.4f, 6.0f }), plot->toBody({ 2.0f, 0.5f, 0.5f }), plot->up); // (the row runs right to left from here: the campfire at the right)
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        for (const Piece& pc : kPieces)
            if (!art::ArtModelFor(pc.id)) { c.waitingFor(std::string(pc.id) + " to load"); return false; }
        c.waitingFor("the first four drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 4 || c.t < 1.0) return false;
        for (const Piece& pc : kPieces)
            c.check(std::string("the plot mesh skips ") + pc.id, gPartArtModel && gPartArtModel(pc.type));
        c.gt("art instances in the first view", ArtDraw_LastCount(), 3.5);
        c.shot("art_early_parts", 100.0);
        c.camera(plot->toBody({ 8.0f, 2.6f, 6.5f }), plot->toBody({ 8.0f, 0.5f, 1.0f }), plot->up);
        return true;
    });
    s.step("the cauldron, distillery and bed", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("the cauldron, distillery and bed drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 3 || c.t < 0.5) return false;
        c.shot("art_early_parts2", 100.0);
        c.camera(plot->toBody({ 11.5f, 2.3f, 6.0f }), plot->toBody({ 12.6f, 0.4f, 0.5f }), plot->up);
        return true;
    });
    s.step("the fence, ladder, snare and millstone", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("the fence, ladder, snare and millstone drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 4 || c.t < 0.5) return false;
        c.shot("art_early_parts3", 100.0);
        return true;
    });
}

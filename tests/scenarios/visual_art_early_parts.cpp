// visual/art-early-parts (#2672 batch B): the campfire, furnace, kiln and chest drawn by their .glb models (models.txt
// "part:campfire", "part:electric_furnace", "part:kiln", "part:chest") in place of their code boxes. In the sandbox by day: the four
// in a row 1.5 m apart (cells 0, 3, 6, 9 along x), seen from the front (+z) and a little above.
// Checks: each model loads, the plot mesh leaves their cells out, the art pass draws all four. Shot: art_early_parts.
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
                          { PartType::Kiln, "part:kiln" }, { PartType::Chest, "part:chest" } };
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
        c.waitingFor("the four drawn (art instances " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 4 || c.t < 1.0) return false;
        for (const Piece& pc : kPieces)
            c.check(std::string("the plot mesh skips ") + pc.id, gPartArtModel && gPartArtModel(pc.type));
        c.gt("art instances drawn", ArtDraw_LastCount(), 3.5);
        c.shot("art_early_parts", 100.0);
        return true;
    });
}

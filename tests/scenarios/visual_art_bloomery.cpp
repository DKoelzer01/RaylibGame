// visual/art-bloomery (#2465): the bloomery and the bellows drawn by their .glb models (resources/data/models.txt
// "part:bloomery", "part:bellows") in place of their code boxes. In the sandbox by day: a bloomery with a bellows against
// its west side, its nozzle toward the furnace, seen from the front (+z, the tap arch) and from the bellows' side. Checks: both models load
// and the plot mesh leaves their cells out (gPartArtModel); the art pass drew both; the plot mesh lost the boxes'
// triangles. Shots: art_bloomery_front, art_bloomery_side, art_bloomery_bellows_top.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "buildtool.h"
#include "machinemodels.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
int trisBefore = 0;
}

SCENARIO("visual/art-bloomery") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("a bloomery with a bellows", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("bloomery placed", BuildTool_Place(*c.body, *plot, { PartType::Bloomery, { 0, 0, 0 }, 0, 0 }, false));
        // A part's front is +z at orientation 0; a quarter turn about up puts the bellows' front (its nozzle) at +x, against
        // the bloomery. The turn is about the origin cell's corner, so origin {-1,0,1} fills cell {-1,0,0}.
        c.check("bellows placed", BuildTool_Place(*c.body, *plot, { PartType::Bellows, { -1, 0, 1 }, (uint8_t)RotateOrientation(0, 1), 0 }, false));
        const int at = plot->partAt({ -1, 0, 0 });
        c.check("the bellows fills the cell west of the bloomery", at >= 0 && plot->parts[at].type == PartType::Bellows);
        // (#2558) a second bellows on another face and the other cell of it: south of cell {1,0,0}, its front (+z) at the
        // furnace. Each gets a tuyere in line with its own nozzle, not at the 2x2 seam.
        c.check("second bellows placed", BuildTool_Place(*c.body, *plot, { PartType::Bellows, { 1, 0, -1 }, 0, 0 }, false));
        // A blast furnace north of it (cells z 3..4) with a bellows against its west side, as the first one.
        c.check("blast furnace placed", BuildTool_Place(*c.body, *plot, { PartType::BlastFurnace, { 0, 0, 3 }, 0, 0 }, false));
        c.check("third bellows placed", BuildTool_Place(*c.body, *plot, { PartType::Bellows, { -1, 0, 4 }, (uint8_t)RotateOrientation(0, 1), 0 }, false));
        c.camera(plot->toBody({ 0.3f, 1.5f, 2.9f }), plot->toBody({ 0.75f, 0.45f, 0.5f }), plot->up); // the front: the tap arch
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:bloomery and part:bellows loaded and drawn");
        if (!art::ArtModelFor("part:bloomery") || !art::ArtModelFor("part:bellows") || !art::ArtModelFor("port:tuyere") ||
            !art::ArtModelFor("part:blast_furnace") ||
            ArtDraw_LastCount() < 2) {
            trisBefore = std::max(trisBefore, plot->meshTriangles()); // still the boxes, before the swap's re-mesh
            return false;
        }
        if (c.t < 1.0) return false;
        c.check("the plot mesh skips the bloomery", gPartArtModel && gPartArtModel(PartType::Bloomery));
        c.check("the plot mesh skips the bellows", gPartArtModel && gPartArtModel(PartType::Bellows));
        c.gt("art instances drawn", ArtDraw_LastCount(), 1.5);
        c.eq("a tuyere drawn at each bellows (#2558)", Machines_AdaptersDrawn(), 3);
        c.metric("plot mesh triangles, boxes", trisBefore, "", false);
        c.metric("plot mesh triangles, models", plot->meshTriangles(), "", false);
        c.lt("the boxes left the plot mesh", plot->meshTriangles(), trisBefore);
        c.shot("art_bloomery_front", 100.0);
        c.camera(plot->toBody({ -1.7f, 1.3f, 2.2f }), plot->toBody({ 0.0f, 0.35f, 0.4f }), plot->up); // the bellows' side
        return true;
    });
    s.step("from the bellows' side", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.shot("art_bloomery_side", 100.0);
        c.camera(plot->toBody({ 0.25f, 3.2f, 0.3f }), plot->toBody({ 0.25f, 0.0f, 0.5f }), plot->up); // above: the nozzle meets the furnace
        return true;
    });
    s.step("the bellows from above", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.shot("art_bloomery_bellows_top", 100.0);
        c.camera(plot->toBody({ 2.2f, 1.1f, -1.6f }), plot->toBody({ 0.75f, 0.2f, 0.0f }), plot->up); // the south bellows
        return true;
    });
    s.step("the second bellows", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.shot("art_bloomery_bellows_south", 100.0);
        c.camera(plot->toBody({ -2.0f, 2.2f, 5.6f }), plot->toBody({ 0.3f, 0.8f, 1.9f }), plot->up); // the blast furnace
        return true;
    });
    s.step("the blast furnace", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.shot("art_blast_furnace", 100.0);
        return true;
    });
}

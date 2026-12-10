// visual/art-assemblers (#2465): the steam and LV assemblers drawn by their .glb models (resources/data/models.txt
// "part:steam_assembler", "part:lv_assembler") in place of their code boxes. In the sandbox by day: the two side by side
// with a cell between them, seen from their front and from behind. Checks: both models load and the plot mesh leaves their
// cells out (gPartArtModel); the art pass drew both; the plot mesh lost the boxes' triangles.
// Shots: art_assemblers_front, art_assemblers_back.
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
int trisBefore = 0;
}

SCENARIO("visual/art-assemblers") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("a steam and an LV assembler", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("steam assembler placed", BuildTool_Place(*c.body, *plot, { PartType::SteamAssembler, { 0, 0, 0 }, 0, 0 }, false));
        c.check("LV assembler placed", BuildTool_Place(*c.body, *plot, { PartType::LvAssembler, { 3, 0, 0 }, 0, 0 }, false));
        c.camera(plot->toBody({ 1.25f, 1.9f, 3.6f }), plot->toBody({ 1.25f, 0.45f, 0.5f }), plot->up); // the fronts face +z
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:steam_assembler and part:lv_assembler loaded and drawn");
        if (!art::ArtModelFor("part:steam_assembler") || !art::ArtModelFor("part:lv_assembler") || ArtDraw_LastCount() < 2) {
            trisBefore = std::max(trisBefore, plot->meshTriangles()); // still the boxes, before the swap's re-mesh
            return false;
        }
        if (c.t < 1.0) return false;
        c.check("the plot mesh skips the steam assembler", gPartArtModel && gPartArtModel(PartType::SteamAssembler));
        c.check("the plot mesh skips the LV assembler", gPartArtModel && gPartArtModel(PartType::LvAssembler));
        c.gt("art instances drawn", ArtDraw_LastCount(), 1.5);
        c.metric("plot mesh triangles, boxes", trisBefore, "", false);
        c.metric("plot mesh triangles, models", plot->meshTriangles(), "", false);
        c.lt("the boxes left the plot mesh", plot->meshTriangles(), trisBefore);
        c.shot("art_assemblers_front", 100.0);
        c.camera(plot->toBody({ 2.6f, 1.8f, -2.2f }), plot->toBody({ 1.25f, 0.45f, 0.5f }), plot->up); // from behind
        return true;
    });
    s.step("from behind", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.shot("art_assemblers_back", 100.0);
        return true;
    });
}

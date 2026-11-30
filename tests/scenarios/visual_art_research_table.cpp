// visual/art-research-table (#2465): the research table drawn by its .glb (models.txt "part:research_table") in place of
// its code box and details. In the sandbox by day: one table, seen from the front-left (the tome and the crystal).
// Checks: the model loads, the plot mesh leaves its cells out, the art pass draws it. Shot: art_research_table.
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
}

SCENARIO("visual/art-research-table") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a research table", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("research table placed", BuildTool_Place(*c.body, *plot, { PartType::ResearchTable, { 0, 0, 0 }, 0, 0 }, false));
        c.camera(plot->toBody({ -0.7f, 1.6f, 2.3f }), plot->toBody({ 0.5f, 0.6f, 0.5f }), plot->up);
        return true;
    });
    s.step("the model loads and swaps in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:research_table loaded and drawn");
        if (!art::ArtModelFor("part:research_table") || ArtDraw_LastCount() < 1 || c.t < 1.0) return false;
        c.check("the plot mesh skips the research table", gPartArtModel && gPartArtModel(PartType::ResearchTable));
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_research_table", 100.0);
        return true;
    });
}

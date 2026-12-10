// visual/art-essence-tank (#2465): the essence tank's frame drawn by its .glb (models.txt "part:essence_tank") in place of
// its code band, with the pulsing essence still code-drawn inside it. In the sandbox by day: one tank, seen from the
// front-left. Checks: the model loads, the plot mesh leaves its cells out, the art pass draws it. Shot: art_essence_tank.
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

SCENARIO("visual/art-essence-tank") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("an essence tank", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("essence tank placed", BuildTool_Place(*c.body, *plot, { PartType::EssenceTank, { 0, 0, 0 }, 0, 0 }, false));
        c.camera(plot->toBody({ -0.9f, 1.5f, 2.2f }), plot->toBody({ 0.5f, 0.5f, 0.5f }), plot->up);
        return true;
    });
    s.step("the model loads and swaps in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:essence_tank loaded and drawn");
        if (!art::ArtModelFor("part:essence_tank") || ArtDraw_LastCount() < 1 || c.t < 1.0) return false;
        c.check("the plot mesh skips the essence tank", gPartArtModel && gPartArtModel(PartType::EssenceTank));
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_essence_tank", 100.0);
        return true;
    });
}

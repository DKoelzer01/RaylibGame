// visual/art-ruin-cache (#2465): the sealed ruin cache drawn by its .glb (models.txt "part:ruin_cache", its own name:
// its cost item is stone, Machines_PartArtId) in place of its code box. In the sandbox by day: one cache, placed by
// hand, seen from the front-left (the lock plate). Checks: the model loads, the plot mesh leaves its cell out, the art
// pass draws it. Shot: art_ruin_cache.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
}

SCENARIO("visual/art-ruin-cache") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a ruin cache", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("ruin cache placed", plot->place({ PartType::RuinCache, { 0, 0, 0 }, 0, 0 }) >= 0);
        c.camera(plot->toBody({ -0.4f, 1.1f, 1.4f }), plot->toBody({ 0.25f, 0.18f, 0.25f }), plot->up);
        return true;
    });
    s.step("the model loads and swaps in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:ruin_cache loaded and drawn");
        if (!art::ArtModelFor("part:ruin_cache") || ArtDraw_LastCount() < 1 || c.t < 1.0) return false;
        c.check("the plot mesh skips the cache", gPartArtModel && gPartArtModel(PartType::RuinCache));
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_ruin_cache", 100.0);
        return true;
    });
}

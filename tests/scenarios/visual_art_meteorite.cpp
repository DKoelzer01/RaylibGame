// visual/art-meteorite (#2465): the meteorite drawn by its .glb (models.txt "part:meteorite") in place of its pitted code
// box. A meteorite's cost item is the ore it breaks into, so its art id is its own name (Machines_PartArtId). In the
// sandbox by day: one meteorite, placed by hand, seen from the side.
// Checks: the ids, the model loads, the plot mesh leaves its cells out, the art pass draws it. Shot: art_meteorite.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "machinemodels.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
}

SCENARIO("visual/art-meteorite") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a meteorite", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        c.check("meteorite art id", Machines_PartArtId(PartType::Meteorite) == "part:meteorite", Machines_PartArtId(PartType::Meteorite));
        c.check("ruin cache art id (its cost item is stone)", Machines_PartArtId(PartType::RuinCache) == "part:ruin_cache");
        c.check("a machine keeps its cost-item id", Machines_PartArtId(PartType::Anvil) == "part:anvil", Machines_PartArtId(PartType::Anvil));
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        // Orientation 0: another turns the 2 x 2 x 2 cells about the origin corner, here into the ground.
        c.check("meteorite placed", plot->place({ PartType::Meteorite, { 0, 0, 0 }, 0, 0 }) >= 0);
        c.camera(plot->toBody({ -1.4f, 1.4f, -1.3f }), plot->toBody({ 0.5f, 0.4f, 0.5f }), plot->up);
        return true;
    });
    s.step("the model loads and swaps in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:meteorite loaded and drawn");
        if (!art::ArtModelFor("part:meteorite") || ArtDraw_LastCount() < 1 || c.t < 1.0) return false;
        c.check("the plot mesh skips the meteorite", gPartArtModel && gPartArtModel(PartType::Meteorite));
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_meteorite", 100.0);
        return true;
    });
}

// visual/art-anvil (#2452): the anvil drawn by its .glb (resources/data/models.txt "part:anvil") in place of its code box,
// with the workpiece on the model's face. In the sandbox by day: an anvil with an iron bloom on it, seen close from two
// sides. Checks: the registry has the model and the plot mesh leaves the anvil's cell out (gPartArtModel); the art pass
// drew an instance; the plot mesh lost the box's triangles; the bloom is drawn by workpiece:bloom (#2577: it was a grey
// bar). Shots: art_anvil_front, art_anvil_side.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "buildtool.h"
#include "factory.h"
#include "inventory.h"
#include "machinemodels.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
int anvil = -1;
int trisBefore = 0;
}

SCENARIO("visual/art-anvil") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("an anvil with a bloom on it", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        if (!c.check("placed", BuildTool_Place(*c.body, *plot, { PartType::Anvil, { 0, 0, 0 }, 0, 0 }, false))) return true;
        anvil = plot->partAt({ 0, 0, 0 });
        inventory.add("iron_bloom", 1);
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil); // watched: its workpiece reaches the main thread (factory_anvil_workpiece)
        c.check("the bloom is put on", BuildTool_AnvilRmb(bodyId, plot->id, anvil, "iron_bloom") == AnvilRmb::Put);
        c.camera(plot->toBody({ 0.5f, 1.3f, -1.0f }), plot->toBody({ 0.5f, 0.5f, 0.5f }), plot->up);
        return true;
    });
    s.step("the model loads and swaps in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:anvil loaded and drawn");
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil); // watched: its workpiece reaches the main thread (factory_anvil_workpiece)
        if (!art::ArtModelFor("part:anvil") || !art::ArtModelFor("workpiece:bloom") || ArtDraw_LastCount() < 1) { // still the box: its mesh, before the swap's re-mesh
            trisBefore = std::max(trisBefore, plot->meshTriangles());
            return false;
        }
        if (c.t < 1.0) return false;
        c.check("the plot mesh skips the anvil (gPartArtModel)", gPartArtModel && gPartArtModel(PartType::Anvil));
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.metric("plot mesh triangles, box", trisBefore, "", false);
        c.metric("plot mesh triangles, model", plot->meshTriangles(), "", false);
        c.lt("the box left the plot mesh", plot->meshTriangles(), trisBefore);
        c.shot("art_anvil_front", 100.0);
        c.camera(plot->toBody({ 1.7f, 1.2f, 0.5f }), plot->toBody({ 0.5f, 0.45f, 0.5f }), plot->up); // from the side: the horn
        return true;
    });
    s.step("from the side", 5.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        if (c.t < 1.0) return false;
        const std::string w = Factory::Workpiece(bodyId, plot->id, anvil);
        c.check("the bloom is the workpiece (drawn on the model's face)", w == "iron_bloom", w);
        c.check("workpiece:bloom loaded", art::ArtModelFor("workpiece:bloom") != nullptr);
        c.eq("the bloom drawn by its .glb, tinted rust-brown (#2577)", Machines_WorkpiecesDrawn(), 1);
        c.shot("art_anvil_side", 100.0);
        return true;
    });
}

// visual/anvil-voxel-workpiece (#5123): the forging workpiece drawn as voxels on the anvil, from the forge grid. In the
// sandbox by day: an iron ingot put on with a hammer head picked starts a session; the voxels drawn are as many as the
// grid's height units (36 at the start). Then half of the solver's strokes are played as the player's: the grid has
// changed and the voxels drawn still follow it. Last, a crosshair ray picks a cell and the cursor and target outline are
// drawn. Shots: anvil_voxels_start, anvil_voxels_worked, anvil_voxels_aimed.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "forgeplay.h"
#include "inventory.h"
#include "machinemodels.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <numeric>
#include <string>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
int anvil = -1;
size_t half = 0, next = 0;
double at = 0.0;
Factory::ForgeHeights first{};
std::vector<ForgeMove> plan;

int Units(const Factory::ForgeHeights& h) { return std::accumulate(h.begin(), h.end(), 0); }
}

SCENARIO("visual/anvil-voxel-workpiece") {
    s.tags = { "visual", "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.needsRender = true;
    s.step("an anvil with an iron ingot and a head's pattern picked", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        if (!c.check("placed", BuildTool_Place(*c.body, *plot, { PartType::Anvil, { 0, 0, 0 }, 0, 0 }, false))) return true;
        anvil = plot->partAt({ 0, 0, 0 });
        inventory.add("iron_ingot", 1);
        c.camera(plot->toBody({ 0.25f, 1.05f, -0.25f }), plot->toBody({ 0.25f, 0.45f, 0.25f }), plot->up); // close over its face
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        Factory::SetPick(bodyId, plot->id, anvil, "iron_hammer_head");
        c.check("the ingot is put on", BuildTool_AnvilRmb(bodyId, plot->id, anvil, "iron_ingot") == AnvilRmb::Put);
        return true;
    });
    s.step("the block, as voxels", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("a session and its voxels");
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        Factory::ForgeSessionView v;
        if (!Factory::ForgeSession(bodyId, plot->id, anvil, v) || Machines_VoxelsDrawn() == 0) { at = c.t; return false; }
        if (c.t < at + 1.0) return false; // the models have loaded
        first = v.state.h;
        c.eq("voxels drawn: the block's 36 units", Machines_VoxelsDrawn(), 36);
        c.eq("no other workpiece model drawn over them", Machines_WorkpiecesDrawn(), 0);
        c.shot("anvil_voxels_start", 100.0);
        plan = Forge_Solve(*v.pattern, v.metalTier);
        half = plan.size() / 2;
        next = 0; at = c.t;
        return true;
    });
    s.step("struck: the voxels follow the grid", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("the strokes to land");
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        if (next < half) { // one stroke a tenth of a second
            if (c.t > at + 0.1) { if (Factory::ForgeStroke(bodyId, plot->id, anvil, plan[next])) ++next; at = c.t; }
            return false;
        }
        if (c.t < at + 1.0) return false;
        Factory::ForgeSessionView v;
        if (!c.check("the session is still there", Factory::ForgeSession(bodyId, plot->id, anvil, v))) return true;
        c.check("the grid has changed", v.state.h != first);
        Factory::ForgeHeights drawn{};
        c.check("the drawn grid is the session's", Factory::ForgeGrid(bodyId, plot->id, anvil, drawn) && drawn == v.state.h);
        c.eq("voxels drawn: the grid's units", Machines_VoxelsDrawn(), Units(v.state.h));
        c.shot("anvil_voxels_worked", 100.0);
        BuildTool_TestAim(bodyId, plot->id, anvil, PartType::Anvil); // keeps the real aim from clearing the cursor
        at = c.t;
        return true;
    });
    s.step("aimed: the cursor's cell and the target's outline", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the marks");
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        Factory::ForgeSessionView v;
        if (!c.check("the session", Factory::ForgeSession(bodyId, plot->id, anvil, v))) return true;
        // the crosshair from the camera onto the face, off its middle (the cursor starts there)
        const Vector3 eye = plot->toBody({ 0.25f, 1.05f, -0.25f });
        const ForgeAimRay ray{ DVec3(eye), Vector3Normalize(Vector3Subtract(plot->toBody({ 0.35f, 0.5f, 0.25f }), eye)) };
        int x = -1, y = -1;
        const bool hit = Machines_ForgeAim(*plot, anvil, v.state.h, ray.origin, ray.dir, x, y);
        ForgePlay_Update(bodyId, plot->id, anvil, true, false, false, &ray);
        if (c.t < at + 1.0) return false;
        c.check("the ray picks a cell off the default", hit && (x != kForgeW / 2 || y != kForgeH / 2));
        c.eq("the cursor's column is the aimed one", ForgePlay_State().cx, x);
        c.eq("the cursor's row is the aimed one", ForgePlay_State().cy, y);
        c.check("marks drawn", Machines_ForgeMarksDrawn() > 4);
        c.shot("anvil_voxels_aimed", 100.0);
        BuildTool_TestAimClear();
        return true;
    });
}

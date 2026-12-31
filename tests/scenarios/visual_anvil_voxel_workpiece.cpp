// visual/anvil-voxel-workpiece (#5123): the forging workpiece drawn as voxels on the anvil, from the forge grid. In the
// sandbox by day: an iron ingot put on with a hammer head picked starts a session; the voxels drawn are as many as the
// grid's height units (36 at the start). Then half of the solver's strokes are played as the player's: the grid has
// changed and the voxels drawn still follow it. Last, a crosshair ray picks a cell and the cursor and target outline are
// drawn. Then (slice 3) the piece cools under working heat (the factory clock skipped ~35 s): a stroke moves nothing and throws no sparks;
// a Reheat makes it glow; a stroke that moves metal throws sparks and shows the hammer. Shots: anvil_voxels_start,
// anvil_voxels_worked, anvil_voxels_aimed, anvil_voxels_cold, anvil_voxels_hot (the same view), anvil_voxels_struck.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "forgeplay.h"
#include "inventory.h"
#include "machinemodels.h"
#include "particles.h"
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
double at = 0.0, struck = 0.0; // struck: wall seconds of the last probe (the factory cools by its own 20 Hz ticks)
uint32_t tick0 = 0;           // the session's tick before the cold stroke
int phase = 0, sparks0 = 0, strokes0 = 0;
Factory::ForgeHeights grid0{};
Color coldTint{};
ForgeAimRay aimRay{};
Factory::ForgeHeights first{};
std::vector<ForgeMove> plan;

int Units(const Factory::ForgeHeights& h) { return std::accumulate(h.begin(), h.end(), 0); }
// A stroke at the cursor that moves metal, tried on a hot copy of the grid.
bool MovingStroke(const Factory::ForgeSessionView& v, ForgeMove& out) {
    for (const ForgeStroke type : { ForgeStroke::Flatten, ForgeStroke::Draw, ForgeStroke::Upset, ForgeStroke::Punch })
        for (const auto& [dx, dy] : { std::pair{ 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 } }) {
            ForgePlayState at = ForgePlay_State(); at.stroke = type; at.dx = dx; at.dy = dy;
            ForgeState copy = v.state; copy.heat = kForgeHeatFull;
            out = ForgePlay_MakeMove(at); out.tick = copy.tick;
            if (Forge_Apply(copy, out, 0, 9, v.metalTier)) return true;
        }
    return false;
}
}

SCENARIO("visual/anvil-voxel-workpiece") {
    s.tags = { "visual", "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 1200.0;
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
        next = 0; at = 0.0; // c.t starts again in the next step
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
        at = 0.0;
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
        aimRay = ray; phase = 0; at = 0.0;
        // (#5785) The cooling is counted in factory ticks, which follow sim time: ~35 s of frames, half an hour without a
        // GPU. Move the factory clock on by a full piece's cooling to under working heat; the next probe reads cold.
        Factory::SkipTicks((kForgeHeatFull - kForgeWorkingHeat + 1) * kTicksPerSecond / Forge_CoolRate(v.metalTier) + 1);
        return true;
    });
    s.step("cold: under working heat a stroke moves nothing and throws no sparks", 900.0, [](ScenarioCtx& c) {
        c.waitingForWall("the piece to cool, then the cold stroke");
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        Factory::ForgeSessionView v;
        if (!Factory::ForgeSession(bodyId, plot->id, anvil, v)) return false;
        ForgePlay_Update(bodyId, plot->id, anvil, true, false, false, &aimRay);
        if (phase == 0) { // the heat is the last stroke's: probe the empty corner (moves nothing) until it reads cold
            if (v.state.heat >= kForgeWorkingHeat) {
                if (GetTime() < struck + 2.0) return false; // wall-clock: paces the probes, the factory cools on its own 20 Hz thread
                ForgeMove probe{}; probe.type = ForgeStroke::Flatten;
                Factory::ForgeStroke(bodyId, plot->id, anvil, probe);
                struck = GetTime(); // wall-clock: as above
                return false;
            }
            if (GetTime() < struck + 0.5) return false; // wall-clock: ticks past the last probe, so the stroke's tick is a later one
            ForgeMove mv{};
            if (!c.check("a stroke that would move metal when hot", MovingStroke(v, mv))) return true;
            sparks0 = Machines_ForgeSparksEmitted(); strokes0 = v.state.strokes; grid0 = v.state.h; tick0 = v.state.tick;
            if (!c.check("the cold stroke is taken", Factory::ForgeStroke(bodyId, plot->id, anvil, mv))) return true;
            phase = 1;
            return false;
        }
        if (v.state.tick == tick0) return false; // the factory has not played it yet
        c.check("under working heat", v.state.heat < kForgeWorkingHeat, TextFormat("heat %d", v.state.heat));
        c.eq("the cold stroke counted nothing", v.state.strokes, strokes0);
        c.check("the cold stroke moved nothing", v.state.h == grid0);
        c.eq("sparks from the cold stroke", Machines_ForgeSparksEmitted() - sparks0, 0);
        c.metric("cold heat, permille", v.state.heat);
        coldTint = Machines_VoxelColourDrawn();
        c.shot("anvil_voxels_cold", 100.0);
        phase = 0; at = 0.0;
        return true;
    });
    s.step("reheated: the piece glows", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the glow");
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        ForgePlay_Update(bodyId, plot->id, anvil, true, false, false, &aimRay);
        if (phase == 0) {
            ForgeMove mv{}; mv.type = ForgeStroke::Reheat;
            if (Factory::ForgeStroke(bodyId, plot->id, anvil, mv)) { phase = 1; at = c.t; }
            return false;
        }
        if (c.t < at + 0.3) return false;
        const Color hot = Machines_VoxelColourDrawn();
        c.check("the hot colour differs from the cold one", hot.r > coldTint.r + 40, TextFormat("cold %d,%d,%d hot %d,%d,%d", coldTint.r, coldTint.g, coldTint.b, hot.r, hot.g, hot.b));
        c.eq("a Reheat throws no sparks", Machines_ForgeSparksEmitted() - sparks0, 0);
        c.shot("anvil_voxels_hot", 100.0);
        phase = 0; at = 0.0;
        return true;
    });
    s.step("struck hot: sparks and the hammer", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the stroke to land");
        Factory::Sync(c.world);
        Factory::View(bodyId, plot->id, anvil);
        Factory::ForgeSessionView v;
        if (!Factory::ForgeSession(bodyId, plot->id, anvil, v)) return false;
        ForgePlay_Update(bodyId, plot->id, anvil, true, false, false, &aimRay); // every frame: a gap is a first look
        if (phase == 0) {
            ForgeMove mv{};
            if (c.t < at + 0.3) return false;
            if (!c.check("a stroke moves metal here", MovingStroke(v, mv))) return true;
            sparks0 = Machines_ForgeSparksEmitted(); strokes0 = v.state.strokes;
            c.check("the stroke is taken", Factory::ForgeStroke(bodyId, plot->id, anvil, mv));
            phase = 1;
            return false;
        }
        if (phase == 1) { if (Machines_ForgeSparksEmitted() > sparks0) { phase = 2; at = c.t; } return false; }
        if (c.t < at + 0.08) return false; // the sparks have left the metal
        c.eq("one more stroke", v.state.strokes, strokes0 + 1);
        c.eq("sparks from the hot stroke", Machines_ForgeSparksEmitted() - sparks0, kForgeSparks);
        c.check("particles alive", Particles_Count() >= kForgeSparks, TextFormat("%d", Particles_Count()));
        c.eq("the hammer is drawn", Machines_ForgeHammersDrawn(), 1);
        c.shot("anvil_voxels_struck", 100.0);
        BuildTool_TestAimClear();
        return true;
    });
}

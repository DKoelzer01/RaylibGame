// visual/machine-states (#2773): a machine's factory status on its .glb. In the sandbox, a millstone drawn by Art's test
// model (assets/models/test/machine_states.glb, #2855: a casing with an emissive panel, a mana_glow strip, a lid fan, and
// clips working / idle / blocked / unpowered) is driven by a hand crank. Cranked with stone it works: the working look,
// posed by its clip (the fan turns). Let go: the look follows the factory's status (no power: unpowered). Then each look in
// turn, forced (Machines_TestLook) for the recording: the panel glows for working and is dark when unpowered, and the
// blocked casing rattles.
#include "scenario.h"
#include "artregistry.h"
#include "buildtool.h"
#include "factory.h"
#include "machinemodels.h"
#include "plots.h"
#include "rotationplot.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
int crank = -1, mill = -1;
double lum[4] = {};
bool seen[4] = {};

int OrientFor(Int3 zTo) { return RotationPlot_OrientFor(zTo); }
bool Place(ScenarioCtx& c, PartType t, Int3 at, int orient = 0) { return BuildTool_Place(*c.body, *plot, RotationPlot_PartAt(t, at, orient), false); }
int Drawn() { int n = 0; for (int l = 0; l < 4; ++l) n += Machines_LookCount((MachineLook)l); return n; }
MachineStatus Status() { return Factory::View(bodyId, plot->id, mill).status; }
MachineLook Expected(MachineStatus s) {
    return s == MachineStatus::Working ? MachineLook::Working : s == MachineStatus::NoPower ? MachineLook::Unpowered
         : s == MachineStatus::Idle || s == MachineStatus::NoLoad ? MachineLook::Idle : MachineLook::Blocked;
}
// Mean luminance of the middle of the screen (the camera looks at the millstone's casing).
double LumMiddle() {
    Image im = LoadImageFromScreen();
    ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const Color* p = (const Color*)im.data;
    double sum = 0.0; int n = 0;
    for (int y = im.height / 3; y < im.height * 2 / 3; ++y)
        for (int x = im.width / 3; x < im.width * 2 / 3; ++x) { const Color k = p[y * im.width + x]; sum += 0.2126 * k.r + 0.7152 * k.g + 0.0722 * k.b; ++n; }
    UnloadImage(im);
    return n ? sum / n : 0.0;
}
}

SCENARIO("visual/machine-states") {
    s.tags = { "visual", "factory", "machines" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    // (#4794) the timeout must cover the steps' deadlines (30+20+30+30 = 110 s) plus a 20% margin for the slow iGPU runner
    s.timeout = 140.0; // 110 s of step deadlines * 1.2 = 132 s, rounded up to 140 s
    s.step("a millstone drawn by the test model, a crank, stone", 30.0, [](ScenarioCtx& c) {
        if (c.T < 1.0) return false;
        if (!plot) {
            terrainTool.creative = true;
            art::ArtModels_TestEntry(Machines_PartArtId(PartType::Millstone), "test/machine_states.glb");
            Machines_ArtChanged();
            const Vector3 dir = c.spawnDirLocal();
            const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
            const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
            const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            plot = c.body->plots->plotFor(ground, 0.0f, true);
            bodyId = c.body->id;
            // As factory/rotation's first millstone: the crank turns a gearbox over a vertical shaft into the millstone.
            const bool ok = Place(c, PartType::HandCrank, { -1, 3, 0 }, OrientFor({ 1, 0, 0 })) && Place(c, PartType::Millstone, { 0, 0, 0 })
                         && Place(c, PartType::Shaft, { 0, 2, 0 }, OrientFor({ 0, 1, 0 })) && Place(c, PartType::Gearbox, { 0, 3, 0 });
            if (!c.check("crank, gearbox, shaft and millstone placed", ok)) return true;
            crank = plot->partAt({ -1, 3, 0 }); mill = plot->partAt({ 0, 0, 0 });
            Factory::Insert(bodyId, plot->id, mill, "stone", 40);
            c.camera(plot->toBody({ 0.5f, 1.4f, 3.4f }), plot->toBody({ 0.5f, 0.7f, 0.5f }), plot->up); // its front (the panel)
            Factory::Sync(c.world);
        }
        c.waitingFor("the test model to draw");
        return Drawn() > 0;
    });
    s.step("cranked: the working look, posed by its clip", 20.0, [](ScenarioCtx& c) {
        Factory::Crank(bodyId, plot->id, crank); Factory::Sync(c.world);
        c.waitingFor(MachineStatusName(Status()));
        if (c.t < 2.0 || Status() != MachineStatus::Working) return false;
        c.eq("the millstone shows the working look", Machines_LookCount(MachineLook::Working), 1);
        c.eq("posed by the model's working clip", Machines_PosedCount(), 1);
        c.grab("working");
        return true;
    });
    s.step("let go: the look follows the status", 30.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        const MachineStatus st = Status();
        c.waitingFor(MachineStatusName(st));
        if (c.t < 1.5 || st == MachineStatus::Working) return false;
        c.check("the factory's status after the crank stops", true, MachineStatusName(st));
        c.eq(TextFormat("the look is %s", MachineLook_Name(Expected(st))), Machines_LookCount(Expected(st)), 1);
        return true;
    });
    s.step("each look in turn", 30.0, [](ScenarioCtx& c) {
        const int l = std::min(3, (int)(c.t / 2.0)); // 2 s each: idle, working, blocked, unpowered
        Machines_TestLook(l);
        if (fmod(c.t, 2.0) > 1.0) { // (after the 0.3 s crossfade; last frame's draw)
            lum[l] = std::max(lum[l], LumMiddle());
            if (Machines_LookCount((MachineLook)l) == 1) seen[l] = true;
        }
        if (c.t < 7.9) return false;
        Machines_TestLook(-1);
        for (int k = 0; k < 4; ++k) {
            c.check(TextFormat("the %s look is drawn", MachineLook_Name((MachineLook)k)), seen[k]);
            c.metric(TextFormat("middle luminance, %s", MachineLook_Name((MachineLook)k)), lum[k], "/255", false);
        }
        c.gt("the working panel glows brighter than the unpowered one", lum[(int)MachineLook::Working] - lum[(int)MachineLook::Unpowered], 3.0); // (8.4 measured)
        return true;
    });
}

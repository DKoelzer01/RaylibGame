// visual/launch-pad (#4326): the launch pad by day for a person to judge: its icon in the hotbar (slot 3, not selected, so
// the hand is empty), one pad and a 2 x 2 deck of pads (the tiling) on the sandbox. Shots: launch_pad_near (about 3 m),
// launch_pad_low (grazing, for floating or z-fighting details) and launch_pad_30m.
#include "scenario.h"
#include "hotbar.h"
#include "inventory.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
void Look(ScenarioCtx& c, Vector3 eye, Vector3 target) { c.camera(plot->toBody(eye), plot->toBody(target), plot->up); }
}

SCENARIO("visual/launch-pad") {
    s.tags = { "visual", "space" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--window", "1920", "1080" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("five pads placed, one in the hotbar", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        inventory.add("launch_pad", 1);
        Hotbar_Bind(2, "launch_pad");
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.01f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const Int3 cells[5] = { { 0, 0, 0 }, { 2, 0, 0 }, { 3, 0, 0 }, { 2, 0, 1 }, { 3, 0, 1 } };
        for (const Int3& cell : cells) c.check("a launch pad placed", plot->place({ PartType::LaunchPad, cell, 0, 0 }) >= 0);
        gScenarioCamera = true;
        Look(c, { 2.0f, 2.2f, -2.4f }, { 2.0f, 0.2f, 0.8f });
        return true;
    });
    s.step("near", 10.0, [](ScenarioCtx& c) {
        Look(c, { 2.0f, 2.2f, -2.4f }, { 2.0f, 0.2f, 0.8f });
        if (c.t < 2.0 || !WorldIdle()) return false;
        c.shot("launch_pad_near", 100.0);
        return true;
    });
    s.step("low", 10.0, [](ScenarioCtx& c) {
        Look(c, { 0.9f, 0.85f, -1.3f }, { 2.2f, 0.3f, 0.6f });
        if (c.t < 1.0) return false;
        c.shot("launch_pad_low", 100.0);
        return true;
    });
    s.step("30 m", 10.0, [](ScenarioCtx& c) {
        Look(c, { 2.0f, 5.0f, -29.0f }, { 2.0f, 0.3f, 0.8f });
        if (c.t < 1.0) return false;
        c.shot("launch_pad_30m", 100.0);
        gScenarioCamera = false;
        return true;
    });
}

// ui/aim-machine-hud (#1796): a pinned aim (BuildTool_TestAim) read by the machine HUD; the recording grabs its frame.
#include "scenario.h"
#include "buildtool.h"
#include "plots.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <memory>

namespace {
Plot* plot = nullptr;
int furnacePart = -1;
}

SCENARIO("ui/aim-machine-hud") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 150.0;
    s.step("settle on foot", 60.0, [](ScenarioCtx& c) {
        player.flyMode = false;
        c.waitingFor("grounded and an idle world");
        return c.T >= 1.0 && player.grounded && WorldIdle();
    });
    s.step("a plot with a furnace, the aim pinned on it", 5.0, [](ScenarioCtx& c) {
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        const Vector3 up = Vector3Normalize(feet);
        const Vector3 e0 = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        const Vector3 n0 = Vector3CrossProduct(up, e0);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(Vector3Add(feet, Vector3Scale(n0, 6.0f)), 0.0f, true);
        if (!plot) { c.fail("no plot"); return true; }
        furnacePart = plot->place({ PartType::Furnace, { 0, 0, 0 }, 0, 0 });
        if (!c.check("the furnace is placed", furnacePart >= 0, TextFormat("place returned %d", furnacePart))) return true;
        BuildTool_TestAim(c.body->id, plot->id, furnacePart, PartType::Furnace);
        return true;
    });
    s.step("the machine HUD reports the pinned target", 8.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false; // MachineInteract resets machineAim each frame; the pin must survive
        c.check("the aim is the furnace", BuildTool_AimedType() == PartType::Furnace, TextFormat("aimed type %d", (int)BuildTool_AimedType()));
        c.check("it is not a controller", !BuildTool_AimingController());
        c.grab("machine-hud-aim");
        return true;
    });
    s.step("clearing releases the aim", 3.0, [](ScenarioCtx& c) {
        if (c.t < 0.3) return false;
        BuildTool_TestAimClear();
        c.check("no aim after clearing", BuildTool_AimedType() == PartType::Count);
        return true;
    });
}

// build/contraption-piston-gesture (#3839 C1): E on a piston engages the drive, E again releases it.
#include "scenario.h"
#include "buildtool.h"
#include "contraption.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "world.h"
#include <raymath.h>
namespace {
Plot* plot = nullptr;
Int3 base{};
Vector3 At(float x, float y, float z) { return plot->toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
}
SCENARIO("build/contraption-piston-gesture") {
    s.tags = { "world", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.step("plot, piston and cube", 20.0, [](ScenarioCtx& c) {
        static bool placed = false;
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (placed) return c.t > 1.0;
        placed = true;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(feet, 0.0f, true);
        base = plot->cellAt(plot->toPlot(feet));
        base.x += 3; base.y += 2; // (clear of the ground; the cube stands in front of the piston)
        const int piston = plot->place({ PartType::Piston, { base.x, base.y, base.z }, 0, 0 });
        const int cube = plot->place({ PartType::Cube, { base.x, base.y, base.z + 1 }, 0, 0 }); // (in front of the piston)
        if (!c.check("piston and cube placed", piston >= 0 && cube >= 0)) return true;
        c.eq("no body before the gesture", (double)(int)Contraption_All().size(), 0.0);
        return true;
    });
    s.step("E assembles, E releases", 15.0, [](ScenarioCtx& c) {
        const Vector3 up = Vector3Normalize(Vector3Subtract(At(0, 1, 0), At(0, 0, 0)));
        const Vector3 face = At(base.x + 0.5f, base.y + 0.5f, base.z + 0.5f);
        c.camera(At(base.x + 0.5f, base.y + 0.5f, base.z - 4.0f), face, up); // (the machine aim casts from the camera)
        auto use = [&c]() {
            PlayerInput in; in.press(Act::Use);
            player.flyMode = false; // (Machine_Update aims only on foot)
            Machine_Update(c.world, in);
            player.flyMode = true;
        };
        static int pressed = 0;
        if (c.t < 0.05) pressed = 0;
        if (c.t < 0.8) return false; // (the piston in view first)
        if (pressed == 0 && c.t > 1.0) {
            pressed = 1;
            use();
            if (!c.check("one body after the first E", (int)Contraption_All().size() == 1)) return true;
            c.eq("unpowered: the drive is idle", Contraption_All()[0].state, kContraptionIdle);
        } else if (pressed == 1 && c.t > 1.8) {
            pressed = 2;
            use();
            c.eq("no body after the second E", (double)(int)Contraption_All().size(), 0.0);
        }
        return c.t > 3.0; // (hold the view)
    });
}

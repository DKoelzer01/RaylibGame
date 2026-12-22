// visual/tubes (#1695): an S-shaped tube run beside a straight belt, each between two chests, then the HUD with the tube
// hotbar item armed. Two pictures (tube_and_belt, tube_hud) and the draw stats.
#include "scenario.h"
#include "beltmodels.h"
#include "belttool.h"
#include "buildtool.h"
#include "factory.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;

void Look(ScenarioCtx& c) { c.camera(plot->toBody({ 2.8f, 2.0f, 4.2f }), plot->toBody({ 2.5f, 0.0f, 1.4f }), plot->up); }
}

SCENARIO("visual/tubes") {
    s.tags = { "factory", "belts", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.step("a belt and an S-shaped tube run between chests", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        bool ok = true;
        for (const Int3 at3 : { Int3{ 0, 0, 0 }, Int3{ 8, 0, 0 }, Int3{ 0, 0, 2 }, Int3{ 8, 0, 4 } })
            ok = BuildTool_Place(*c.body, *plot, { PartType::Chest, at3, 0 }, false) && ok;
        if (!c.check("four chests placed", ok)) return true;
        // the chests' facing sides: the first cell east of the west chest, the west face of the east one
        int xa = 0, xb = 8;
        while (plot->partAt({ xa + 1, 0, 0 }) == plot->partAt({ 0, 0, 0 })) ++xa;
        while (xb > 0 && plot->partAt({ xb - 1, 0, 0 }) == plot->partAt({ 8, 0, 0 })) --xb;
        ConduitRun belt; belt.material = kBeltMaterial; belt.points = { { xa * 8 + 6, 0, 4 }, { xb * 8, 0, 4 } };
        ConduitRun tube; tube.kind = ConduitKind::Tube; tube.size = kTubeWidth; tube.material = kTubeMaterial;
        tube.points = { { xa * 8 + 6, 0, 20 }, { 40, 0, 20 }, { 40, 0, 36 }, { xb * 8, 0, 36 } };
        c.check("the belt added", plot->addBelt(belt) > 0);
        c.check("the tube added", plot->addRun(tube) > 0);
        Factory::Sync(c.world);
        Look(c);
        return true;
    });
    s.step("stone into both west chests", 10.0, [](ScenarioCtx& c) {
        Look(c);
        Factory::Sync(c.world);
        const int a = plot->partAt({ 0, 0, 0 }), b = plot->partAt({ 0, 0, 2 });
        c.waitingFor("the factory has the plot");
        if (!Factory::View(bodyId, plot->id, a).valid) return false;
        Factory::Insert(bodyId, plot->id, a, "stone", 64);
        Factory::Insert(bodyId, plot->id, b, "stone", 64);
        return true;
    });
    s.step("both drawn", 10.0, [](ScenarioCtx& c) {
        Look(c);
        Factory::Sync(c.world);
        if (c.t < 5.0) return false;
        const BeltDrawStats& st = Belts_LastStats();
        c.eq("two runs drawn", st.runs, 2);
        c.eq("belt segment and three tube segments", st.segments, 4);
        c.shot("tube_and_belt");
        return true;
    });
    s.step("the tube item armed: HUD", 15.0, [](ScenarioCtx& c) {
        // On foot: flying turns build mode off, so stand the player where the camera was and take the tube item in hand.
        static bool armed = false;
        if (!armed) {
            armed = true;
            c.camera(plot->toBody({ 2.8f, 1.8f, 4.2f }), plot->toBody({ 2.5f, 0.0f, 1.4f }), plot->up);
            player.flyMode = false;
            inventory.add("tube", 20);
            Hotbar_Bind(0, "tube");
            Hotbar_Press(0, false);
        }
        if (c.t < 3.0) return false;
        c.check("the tube tool is armed", BeltTool_On());
        c.shot("tube_hud");
        return true;
    });
}

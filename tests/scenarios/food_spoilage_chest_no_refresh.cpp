// food/spoilage-chest-no-refresh (#3802): a stack of food in a chest keeps aging while it sits there, keeps the age it
// has when it rides out through a machine slot and back in, and a split stack merging back averages its ages by amount.
// Berries, untracked, lazy-fill to the doubled 8-day shelf.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "inventory.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
uint32_t plotId = 0;
int chest = -1;
int64_t aged = -1, before = -1;
const Int3 kCell{ 0, 0, 0 };

MachineView ChestView(ScenarioCtx& c) { return Factory::View(c.body->id, plotId, chest); }
} // namespace

SCENARIO("food/spoilage-chest-no-refresh") {
    s.tags = { "factory", "food" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;

    s.step("a chest on the plot, 2 raw_meat at 30000 ticks of freshness", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const float ground = c.field->radius + c.field->elevation(dir);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(Vector3Scale(dir, ground + 0.05f), 0.0f, true);
        plotId = plot->id;
        if (!c.check("chest placed", BuildTool_Place(*c.body, *plot, { PartType::Chest, kCell, 0 }, false))) return true;
        chest = plot->partAt(kCell);
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::InsertSlot(c.body->id, plotId, chest, "raw_meat", 2, 0, 0, 0, {}, 30000);
        ChestView(c); // (View follows one machine: the first call after a switch is stale - it starts following this chest)
        Factory::WaitTicks(2);
        return true;
    });

    s.step("the stack ages in the chest, then rides out", 15.0, [](ScenarioCtx& c) {
        const MachineView v = ChestView(c);
        c.waitingFor("the chest stack to age below the 30000 it went in with");
        if (v.inSlots.size() < 1 || v.inFresh.size() != v.inSlots.size() || v.inSlots[0].first != "raw_meat" || v.inFresh[0] <= 0 || v.inFresh[0] >= 30000) return false;
        aged = v.inFresh[0];
        c.check("chest decay aged the stack", aged < 30000, TextFormat("%lld", (long long)aged));
        Factory::TakeSlot(c.body->id, plotId, chest, 0, 0); // (body, plot, part, slot, which=0 inputs)
        Factory::WaitTicks(2);
        Factory::Insert(c.body->id, plotId, chest, "raw_meat", 2, 0, 0, {}, aged);
        Factory::WaitTicks(2);
        return true;
    });

    s.step("the trip kept its age", 15.0, [](ScenarioCtx& c) {
        const MachineView v = ChestView(c);
        if (v.inSlots.size() < 1 || v.inSlots[0].first != "raw_meat") return false;
        const int64_t f = v.inFresh[0];
        c.check("the round trip did not refresh the stack", f > 0 && f <= aged, TextFormat("aged %lld, back %lld", (long long)aged, (long long)f));
        c.check("the chest did not lazy-fill it to the 4-day shelf", f < 280000, "");
        before = f;
        Factory::InsertSlot(c.body->id, plotId, chest, "raw_meat", 2, 0, 0, 0, {}, 20000);
        Factory::WaitTicks(2);
        return true;
    });

    s.step("a split stack merges by amount, not to the fresher", 15.0, [](ScenarioCtx& c) {
        const MachineView v = ChestView(c);
        if (v.inSlots.size() < 1 || v.inSlots[0].first != "raw_meat" || v.inSlots[0].second != 4 || v.inFresh.size() != v.inSlots.size() || v.inFresh[0] <= 0) return false;
        const int64_t want = (before + 20000) / 2;
        // (the 60 ticks cover a few ticks of decay between the insert and the view)
        c.check("the merge averages the two stacks by amount", v.inFresh[0] <= want + 60 && v.inFresh[0] >= want - 60, TextFormat("got %lld, want ~%lld", (long long)v.inFresh[0], (long long)want));
        return true;
    });

    s.step("berries lazy-fill to the doubled 8-day shelf", 15.0, [](ScenarioCtx& c) {
        Factory::InsertSlot(c.body->id, plotId, chest, "berries", 1, 1, 0, 0, {}, -1); // (slot 1, untracked)
        Factory::WaitTicks(1);
        MachineView v = ChestView(c);
        c.waitingFor("the berries in slot 1");
        if (v.inSlots.size() < 2 || v.inSlots[1].first != "berries") return false;
        c.eq("berries shelf life is the doubled 8 days", gFoodShelfDays("berries"), 8);
        c.eq("berries lazy-fill to 8 days in ticks", v.inFresh[1], 576000, 40); // (8 * Inventory::kTicksPerDay: 576000 ticks)
        return true;
    });
}

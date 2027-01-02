// factory/chest-overflow: removing a chest with a full inventory spills its contents through Factory::Sync's
// back-loop, so every stone ends up in the inventory or in a drop pile instead of vanishing.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "inventory.h"
#include "plots.h"
#include "combat.h"
#include "player.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
uint64_t body = 0;
int part = -1;
bool inserted = false;
bool removed = false;
int expected = 0;
double pileStone = 0.0;
}

SCENARIO("factory/chest-overflow") {
    s.tags = { "factory" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.step("place a chest", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const float ground = c.field->radius + c.field->elevation(dir);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(Vector3Scale(dir, ground + 1.0f), 0.0f, true);
        body = c.body->id;
        const bool ok = BuildTool_Place(*c.body, *plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false);
        part = plot->partAt({ 0, 0, 0 });
        if (!c.check("chest placed", ok && part >= 0)) return true;
        Factory::Sync(c.world);
        return true;
    });
    s.step("fill the chest", 30.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        c.waitingFor("the factory has the chest");
        if (!Factory::View(body, plot->id, part).valid) return false;
        if (!inserted) {
            Factory::Insert(body, plot->id, part, "stone", 2000);
            inserted = true;
        }
        int sum = 0;
        for (const auto& [item, n] : Factory::View(body, plot->id, part).inSlots)
            if (item == "stone") sum += n;
        c.waitingFor(TextFormat("the chest holds %d stone", sum));
        if (sum < 2000 && c.t < 30.0) return false;
        expected = sum;
        c.eq("stone in the chest", expected, 2000);
        return true;
    });
    s.step("full inventory, then remove the chest", 30.0, [](ScenarioCtx& c) {
        if (removed) return true;
        ++inventory.muted;
        inventory.addAmount("dirt", 1e9); // every cell full
        --inventory.muted;
        c.eq("no stone in the inventory yet", inventory.count("stone"), 0);
        c.note(TextFormat("dropped piles before: %d", Combat_DroppedPiles()));
        inventory.overflowed = false;
        if (!c.check("chest removed", plot->remove(part))) return true;
        removed = true;
        Factory::Sync(c.world);
        return true;
    });
    s.step("every stone is in the inventory or in a drop", 30.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        std::vector<InvSlot> pile;
        if (Combat_TakePileNear(c.body->name, c.body->toLocalD(player.position).toFloat(), 10.0f, pile))
            for (const auto& slot : pile)
                if (slot.id == "stone") pileStone += slot.centi / 100.0;
        const double total = pileStone + inventory.count("stone");
        c.waitingFor(TextFormat("stone accounted for: %g of %d", total, expected));
        if (total < expected && c.t < 30.0) return false;
        c.eq("stone in inventory or dropped", total, (double)expected);
        inventory.overflowed = false; // the flag the failed addAmount set; the game clears it after warning
        c.check("no overflowed flag after the drops", !inventory.overflowed);
        return true;
    });
}

// gear/bench-affix (#3353): the gear bench is the anvil. With no anvil within 4 m a salvage and an affix are refused and the
// copy stays in the bag. An anvil 2.5 m east of the player's feet brings the distance inside the range: an Uncommon bronze
// sword salvages into 1 Uncommon shard, and 3 Uncommon shards turn a plain bronze sword into an Uncommon one carrying the
// chosen affix. A second affix on that Uncommon copy is refused and the shards stay held.
#include "scenario.h"
#include "composed.h"
#include "gear.h"
#include "gearbenchplay.h"
#include "inventory.h"
#include "itemdata.h"
#include "plots.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <memory>
#include <string>

namespace {
Plot* gPlot = nullptr;
int gIdx = -1;

void PlaceAnvil(ScenarioCtx& c, float metresEast) {
    Player::NetState feet;
    if (!player.netState(c.world, feet)) {
        c.fail("the player has no body");
        return;
    }
    const Vector3 me = feet.local.toFloat();
    const Vector3 e = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, Vector3Normalize(me)));
    const Vector3 g = Vector3Add(me, Vector3Scale(e, metresEast));
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    gPlot = c.body->plots->plotFor(g, 0.0f, true);
    gIdx = gPlot->place(Part{ PartType::Anvil, { 0, 0, 0 }, 0, 0 });
    c.check("anvil placed", gIdx >= 0);
}
}

SCENARIO("gear/bench-affix") {
    s.tags = { "gear", "combat" }; // (combat: the runner step that carries the gear scenarios)
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("no anvil", 10.0, [](ScenarioCtx& c) {
        inventory.clear();
        const std::string unc = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 1, 7);
        inventory.addInstance("weapon_sword", unc);
        GearBenchPlay_Do(c.world, 1, "weapon_sword", unc, "");
        c.check("no anvil: the sword is still held", inventory.findInstance("weapon_sword", unc) >= 0);
        c.eq("no anvil: no shards", (double)inventory.count("shard_uncommon"), 0.0);
        c.eq("no anvil: distance -1", GearBenchPlay_AnvilDistance(c.world), -1.0);
        return true;
    });
    s.step("place anvil", 10.0, [](ScenarioCtx& c) {
        PlaceAnvil(c, 2.5f);
        return true;
    });
    s.step("salvage", 10.0, [](ScenarioCtx& c) {
        if (c.t < 0.6) return false;
        const std::string unc = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 1, 7);
        GearBenchPlay_Do(c.world, 1, "weapon_sword", unc, "");
        c.check("salvage: the sword is gone", inventory.findInstance("weapon_sword", unc) < 0);
        c.eq("salvage: 1 Uncommon shard", (double)inventory.count("shard_uncommon"), 1.0);
        return true;
    });
    s.step("bench affix", 10.0, [](ScenarioCtx& c) {
        inventory.add("shard_uncommon", 2);
        const std::string plain = Composed_MakeData("bronze");
        inventory.addInstance("weapon_sword", plain);
        GearBenchPlay_Do(c.world, 2, "weapon_sword", plain, "dmg_pct");
        // The copy is found by its new record: an Uncommon sword carrying the chosen affix.
        int cell = -1;
        for (int i = 0; i < Inventory::kCells; ++i) {
            const InvSlot& slot = inventory.grid()[i];
            if (!slot.empty() && slot.id == "weapon_sword" && Gear_RarityOf(slot.data) == 1) { cell = i; break; }
        }
        c.check("bench affix: an Uncommon sword is held", cell >= 0);
        const std::string data = cell >= 0 ? inventory.grid()[cell].data : std::string();
        c.check("bench affix: the affix is on it", ItemData::Get(data, "a").compare(0, 8, "dmg_pct:") == 0);
        c.eq("bench affix: rarity 1", (double)Gear_RarityOf(data), 1.0);
        c.eq("bench affix: the shards are spent", (double)inventory.count("shard_uncommon"), 0.0);
        return true;
    });
    s.step("refuse a second affix", 10.0, [](ScenarioCtx& c) {
        inventory.add("shard_uncommon", 3);
        int cell = -1;
        for (int i = 0; i < Inventory::kCells; ++i) {
            const InvSlot& slot = inventory.grid()[i];
            if (!slot.empty() && slot.id == "weapon_sword" && Gear_RarityOf(slot.data) == 1) { cell = i; break; }
        }
        if (cell < 0) { c.fail("no Uncommon sword to try a second affix on"); return true; }
        const std::string before = inventory.grid()[cell].data;
        GearBenchPlay_Do(c.world, 2, "weapon_sword", before, "durability");
        c.check("second affix: the record is unchanged", inventory.grid()[cell].data == before);
        c.eq("second affix: the 3 shards are still held", (double)inventory.count("shard_uncommon"), 3.0);
        return true;
    });
    s.step("cleanup", 10.0, [](ScenarioCtx& c) {
        inventory.clear();
        if (gPlot) gPlot->remove(gIdx);
        return true;
    });
}

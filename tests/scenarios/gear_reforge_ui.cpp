// gear/reforge-ui (#3354): the Crafting tab's Gear bench with Reroll and Raise lines under each rarity copy.
#include "scenario.h"
#include "armour.h"
#include "composed.h"
#include "gameui.h"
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
Plot* gReforgePlot = nullptr;
int gReforgeIdx = -1;
bool gRerollDone = false;
bool gRaiseDone = false;

void PlaceReforgeAnvil(ScenarioCtx& c, float metresEast) {
    Player::NetState feet;
    if (!player.netState(c.world, feet)) {
        c.fail("the player has no body");
        return;
    }
    const Vector3 me = feet.local.toFloat();
    const Vector3 e = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, Vector3Normalize(me)));
    const Vector3 g = Vector3Add(me, Vector3Scale(e, metresEast));
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    gReforgePlot = c.body->plots->plotFor(g, 0.0f, true);
    gReforgeIdx = gReforgePlot->place(Part{ PartType::Anvil, { 0, 0, 0 }, 0, 0 });
    c.check("anvil placed", gReforgeIdx >= 0);
}
}

SCENARIO("gear/reforge-ui") {
    s.tags = { "gear", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.args = { "--day", "--record-hud", "1" };

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("stage", 10.0, [](ScenarioCtx& c) {
        PlaceReforgeAnvil(c, 2.5f);
        inventory.clear();
        const std::string rare = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
        const std::string uncommon = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 1, 5);
        const std::string epic = Gear_RollForTest("armour_chest", Armour_DefaultData("bronze"), 3, 9);
        const std::string mythic = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 4, 3);
        inventory.addInstance("weapon_sword", rare);
        inventory.addInstance("weapon_sword", uncommon);
        inventory.addInstance("armour_chest", epic);
        inventory.addInstance("weapon_sword", mythic);
        inventory.add("shard_rare", 5);
        inventory.add("shard_epic", 4);
        inventory.add("shard_mythic", 6);
        gRerollDone = false;
        gRaiseDone = false;
        return true;
    });
    s.step("open", 10.0, [](ScenarioCtx& c) {
        static bool opened = false;
        if (!opened) { opened = true; GameUI_ShowScreen(GameScreen::Crafting); }
        if (c.t < 0.5) return false;
        c.check("the window is open", GameUI_InventoryOpen());
        c.between("the anvil is within the bench range", GearBenchPlay_AnvilDistance(c.world), 0.0, kGearBenchRange);
        if (c.t < 2.0) return false;
        c.keepCapture("Crafting tab: Gear bench with Reroll and Raise lines under each rarity copy, the Mythic copy says Ancient needs Ancient essence (#3354)");
        return true;
    });
    s.step("reroll", 10.0, [](ScenarioCtx& c) {
        if (!gRerollDone) {
            gRerollDone = true;
            const std::string rare = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
            GearBenchPlay_Do(c.world, 3, "weapon_sword", rare, "");
        }
        c.check("2 Rare shards spent", inventory.count("shard_rare") == 3);
        bool hasRare = false;
        for (const InvSlot& slot : inventory.grid()) {
            if (!slot.empty() && slot.id == "weapon_sword" && Gear_RarityOf(slot.data) == 2) { hasRare = true; break; }
        }
        c.check("the inventory holds a rarity 2 sword", hasRare);
        if (c.t < 1.0) return false;
        c.keepCapture("after rerolling the Rare sword: 2 Rare shards spent (#3354)");
        return true;
    });
    s.step("raise", 10.0, [](ScenarioCtx& c) {
        if (!gRaiseDone) {
            gRaiseDone = true;
            std::string uncommon;
            for (const InvSlot& slot : inventory.grid()) {
                if (!slot.empty() && slot.id == "weapon_sword" && Gear_RarityOf(slot.data) == 1) { uncommon = slot.data; break; }
            }
            GearBenchPlay_Do(c.world, 4, "weapon_sword", uncommon, "");
            c.check("0 Rare shards after raising", inventory.count("shard_rare") == 0);
            int rareSwords = 0;
            for (const InvSlot& slot : inventory.grid()) {
                if (!slot.empty() && slot.id == "weapon_sword" && Gear_RarityOf(slot.data) == 2) ++rareSwords;
            }
            c.check("2 rarity 2 swords", rareSwords == 2);
            std::string epic;
            for (const InvSlot& slot : inventory.grid()) {
                if (!slot.empty() && slot.id == "armour_chest" && Gear_RarityOf(slot.data) == 3) { epic = slot.data; break; }
            }
            GearBenchPlay_Do(c.world, 4, "armour_chest", epic, "");
            c.check("0 Mythic shards after raising", inventory.count("shard_mythic") == 0);
            bool hasMythicChest = false;
            for (const InvSlot& slot : inventory.grid()) {
                if (!slot.empty() && slot.id == "armour_chest" && Gear_RarityOf(slot.data) == 4) { hasMythicChest = true; break; }
            }
            c.check("a rarity 4 chest exists", hasMythicChest);
        }
        if (c.t < 1.0) return false;
        c.keepCapture("after raising the Uncommon sword to Rare and the Epic chest to Mythic (#3354)");
        return true;
    });
    s.step("cleanup", 10.0, [](ScenarioCtx& c) {
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        inventory.clear();
        if (gReforgePlot) gReforgePlot->remove(gReforgeIdx);
        return true;
    });
}

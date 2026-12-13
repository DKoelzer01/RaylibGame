// gear/bench-ui (#3353): the Crafting tab's Gear bench section. An anvil 2.5 m east of the player's feet puts the distance
// inside the range, so the section shows the shards held, Salvage on the Rare sword and the Epic chest, and the affix lists
// of the two plain copies. Salvaging the Rare sword adds 2 Rare shards to the 2 already held.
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

SCENARIO("gear/bench-ui") {
    s.tags = { "gear", "visual" }; // (visual: local-only, for the capture)
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.args = { "--day", "--record-hud", "1" }; // (the recorder grabs after the UI: the Crafting tab is what this scenario shows)

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("stage", 10.0, [](ScenarioCtx& c) {
        PlaceAnvil(c, 2.5f);
        inventory.clear();
        // the two copies the bench offers Salvage on, and the two plain ones it lists affixes for
        const std::string rare = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
        const std::string epic = Gear_RollForTest("armour_chest", Armour_DefaultData("bronze"), 3, 9);
        inventory.addInstance("weapon_sword", rare);
        inventory.addInstance("armour_chest", epic);
        inventory.addInstance("weapon_sword", Composed_MakeData("bronze"));
        inventory.addInstance("armour_chest", Armour_DefaultData("bronze"));
        inventory.add("shard_uncommon", 4);
        inventory.add("shard_rare", 2);
        return true;
    });
    s.step("open", 10.0, [](ScenarioCtx& c) {
        static bool opened = false;
        if (!opened) { opened = true; GameUI_ShowScreen(GameScreen::Crafting); }
        if (c.t < 0.5) return false; // the anvil's distance settles once the player has stood still
        c.check("the window is open", GameUI_InventoryOpen());
        c.between("the anvil is within the bench range", GearBenchPlay_AnvilDistance(c.world), 0.0, kGearBenchRange);
        if (c.t < 2.0) return false;
        c.keepCapture("Crafting tab: Gear bench section with shards, Salvage on the Rare sword and Epic chest, Add affix lists for the plain sword and chest (#3353)");
        return true;
    });
    s.step("salvage click", 10.0, [](ScenarioCtx& c) {
        const std::string rare = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7);
        GearBenchPlay_Do(c.world, 1, "weapon_sword", rare, "");
        if (c.t < 1.0) return false;
        c.keepCapture("after salvaging the Rare sword: 2 Rare shards more (#3353)");
        c.check("2 Rare shards more", inventory.count("shard_rare") == 4);
        return true;
    });
    s.step("cleanup", 10.0, [](ScenarioCtx& c) {
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        inventory.clear();
        if (gPlot) gPlot->remove(gIdx);
        return true;
    });
}

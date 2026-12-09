// gear/tooltip-rarity (#3351): a Rare sword and a Rare chest in the bag show their rarity header, affix lines and compare lines
// in colour, and a coloured edge on the cell; the worn plain chest's tooltip is the same panel without them.
//   strings: the header, an affix line and the compare lines the tooltip is built from.
//   sword:   the Rare sword's cell hovered (compare against the plain sword in the selected hotbar cell).
//   chest:   the Rare chest's cell hovered (compare against the worn plain chest).
//   worn:    the worn chest's slot hovered.
#include "scenario.h"
#include "armour.h"
#include "composed.h"
#include "gameui.h"
#include "gear.h"
#include "hotbar.h"
#include <utility>
#include "geartip.h"
#include "inventory.h"
#include "itemdata.h"
#include "player.h"
#include "survival.h"
#include "world.h"
#include <string>

namespace {
std::string RareSword() { return Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7); }
std::string RareChest() { return ItemData::Set(ItemData::Set(Armour_DefaultData("bronze"), "r", "2"), "a", "res_slash:60,flat_armour:1200"); }
}

SCENARIO("gear/tooltip-rarity") {
    s.tags = { "combat", "gear", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.args = { "--day" };

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("strings", 5.0, [](ScenarioCtx& c) {
        Armour_Dress(survival.worn, "bronze");
        inventory.addInstance("weapon_sword", RareSword());
        inventory.addInstance("armour_chest", RareChest());
        const GearLine head = Gear_HeaderLine("Bronze sword", RareSword());
        c.check("header names the rarity", head.text == "Bronze sword  (Rare)");
        c.check("header in the rarity colour", head.rgb == Gear_RarityColour(2));
        c.check("the sword has affix lines", Gear_AffixLines("weapon_sword", RareSword(), true).size() == 2);
        const std::vector<GearLine> cmp = GearTip_Lines("armour_chest", RareChest(), "armour_chest", survival.worn.data[1]);
        c.check("two compare lines", cmp.size() == 2);
        c.check("armour line", cmp.size() == 2 && cmp[0].text == "vs worn: Armour +0.5");
        c.check("slash line", cmp.size() == 2 && cmp[1].text == "vs worn: Slash +2%");
        // the plain sword goes on the hotbar and is selected, so the Rare one compares against it
        inventory.addInstance("weapon_sword", Composed_MakeData("bronze"));
        const int plain = inventory.findInstance("weapon_sword", Composed_MakeData("bronze"));
        c.check("the plain sword is in the bag", plain >= 0);
        const int held = Inventory::kGrid + Hotbar_Selected(); // the hotbar's selected cell is what a weapon compares against
        if (plain >= 0 && plain != held) std::swap(inventory.grid()[plain], inventory.grid()[held]);
        c.check("the sword compares against it", GearTip_Lines("weapon_sword", RareSword(), "weapon_sword", Composed_MakeData("bronze")).size() >= 1);
        return true;
    });
    s.step("open", 4.0, [](ScenarioCtx& c) {
        static bool opened = false;
        if (!opened) { opened = true; GameUI_ShowScreen(GameScreen::Inventory); }
        if (c.t < 0.5) return false;
        c.check("the window is open", GameUI_InventoryOpen());
        return true;
    });
    s.step("sword", 4.0, [](ScenarioCtx& c) {
        const int cell = inventory.findInstance("weapon_sword", RareSword());
        GameUI_TestHover(cell);
        if (c.t < 1.5) return false;
        c.check("the Rare sword is in the bag", cell >= 0);
        c.keepCapture("Rare sword tooltip: blue header, blue affix lines, the cell's blue edge (#3351)");
        return true;
    });
    s.step("chest", 4.0, [](ScenarioCtx& c) {
        const int cell = inventory.findInstance("armour_chest", RareChest());
        GameUI_TestHover(cell);
        if (c.t < 1.5) return false;
        c.check("the Rare chest is in the bag", cell >= 0);
        c.keepCapture("Rare chest tooltip: header, Armour_Text, affix lines, green vs worn lines (#3351)");
        GameUI_TestHover(-1);
        return true;
    });
    s.step("worn", 4.0, [](ScenarioCtx& c) {
        GameUI_TestHoverArmour(1);
        if (c.t < 1.5) return false;
        c.keepCapture("Worn plain chest tooltip: no header, no affix lines (#3351)");
        GameUI_TestHoverArmour(-1);
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        Armour_Dress(survival.worn, "");
        return true;
    });
}

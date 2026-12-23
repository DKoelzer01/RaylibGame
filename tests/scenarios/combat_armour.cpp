// combat/armour-damage (#1220): what a hit takes off the player before it lands, and what the worn pieces weigh.
//   bare:    8 blunt lands whole; the player's poise is 15.
//   hide:    a leather set stops 52.5% of an 8 slash (#3687: flat 1 under the 40% resist) and more of the same blunt; light load.
//   steel:   the set's own resistances and flat armour, heavy (x1.6 stamina) and enough poise to pass 40.
//   quality: a 130% iron chest stops more of a 20 blunt than the same chest at 100%.
//   bag:     a piece worn from the bag, taken off again, and the player bare once more.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "damage.h"
#include "player.h"
#include "playersession.h"
#include "survival.h"
#include "world.h"
#include "armour.h"
#include "inventory.h"
#include "itemdata.h"
#include "gameui.h"
#include <raymath.h>
#include <string>

namespace {
// A hit on the local player, fresh each time: no stagger or poise carry-over between the sets.
float Hit(DamageType t, float amount) {
    survival.health = 100.0f;
    survival.poise.value = survival.poise.max;
    survival.poise.stagger = 0.0f;
    survival.poise.immune = 0.0f;
    survival.hyperArmour = false;
    DamageEvent e; e.amount = amount; e.type = t;
    return Combat_Damage(LocalSession(), e).dealt;
}

void Dress(const char* set) { // (a plate material: "leather", "bronze", "iron", "steel"; "" bare)
    Armour_Dress(survival.worn, set);
    Combat_RefreshArmour(survival, 0.0f);
}
}

SCENARIO("combat/armour-damage") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;

    // The player stands at the start: animals are simulated only near a player (a bench camera in the air is none).
    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) { return c.t >= 0.5; });
    s.step("unarmoured", 2.0, [](ScenarioCtx& c) {
        Dress("");
        c.near("blunt 8 lands whole", Hit(DamageType::Blunt, 8.0f), 8.0, 1e-3);
        c.near("poise 15", survival.poise.max, 15.0, 1e-3);
        c.check("light load", survival.loadClass == LoadClass::Light);
        return true;
    });
    s.step("hide set", 2.0, [](ScenarioCtx& c) {
        Dress("leather");
        const float slash = Hit(DamageType::Slash, 8.0f);
        c.near("slash 8 through hide", slash, 8.0f * (1.0f - 0.40f) - 1.0f, 0.02);
        c.near("hide stops 52.5% of that hit", 1.0f - slash / 8.0f, 0.525, 0.01);
        const float blunt = Hit(DamageType::Blunt, 8.0f);
        c.gt("hide stops more blunt than slash", 1.0f - blunt / 8.0f, 1.0f - slash / 8.0f);
        c.check("hide is light", survival.loadClass == LoadClass::Light);
        return true;
    });
    s.step("steel set", 2.0, [](ScenarioCtx& c) {
        Dress("steel");
        const Resistances r = Armour_SetResist("steel");
        c.near("slash 8 through steel", Hit(DamageType::Slash, 8.0f),
               std::max(8.0f * (1.0f - r.r[(int)DamageType::Slash]) - r.armour, 0.8f), 0.02);
        c.check("steel is heavy", survival.loadClass == LoadClass::Heavy);
        c.near("stamina scale", survival.staminaScale, 1.6, 1e-3);
        c.gt("poise max above hide's", survival.poise.max, 40.0);
        return true;
    });
    s.step("quality", 2.0, [](ScenarioCtx& c) {
        const std::string good = Armour_DefaultData("iron", 130), plain = Armour_DefaultData("iron");
        Dress("");
        survival.worn.id[1] = "armour_chest";
        survival.worn.data[1] = plain;
        Combat_RefreshArmour(survival, 0.0f);
        const float a = Hit(DamageType::Blunt, 20.0f);
        survival.worn.data[1] = good;
        Combat_RefreshArmour(survival, 0.0f);
        const float b = Hit(DamageType::Blunt, 20.0f);
        c.lt("a 130% chest stops more than a 100% one", b, a);
        return true;
    });
    s.step("bag", 2.0, [](ScenarioCtx& c) {
        Dress("");
        inventory.addInstance("armour_head", Armour_DefaultData("bronze", 110));
        c.check("worn from the bag", Armour_Wear(survival.worn, inventory, "armour_head", Armour_DefaultData("bronze", 110)));
        c.check("it left the bag", inventory.findInstance("armour_head", Armour_DefaultData("bronze", 110)) < 0);
        c.check("take it off", Armour_TakeOff(survival.worn, inventory, ArmourSlot::Head));
        c.check("it is back in the bag", inventory.findInstance("armour_head", Armour_DefaultData("bronze", 110)) >= 0);
        Dress("");
        c.near("blunt 8 lands whole again", Hit(DamageType::Blunt, 8.0f), 8.0, 1e-3);
        survival.health = 100.0f;
        return true;
    });
}

SCENARIO("combat/armour-ui") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("dress and open", 6.0, [](ScenarioCtx& c) {
        static bool opened = false;
        if (!opened) {
            opened = true;
            Dress("bronze");
            GameUI_ShowScreen(GameScreen::Inventory);
            GameUI_TestHoverArmour(1);
        }
        c.check("the window is open", GameUI_InventoryOpen());
        c.check("four pieces worn", !survival.worn.id[0].empty() && !survival.worn.id[1].empty() && !survival.worn.id[2].empty() && !survival.worn.id[3].empty());
        if (c.t < 2.5) return false;
        c.keepCapture("You panel with a bronze set worn, the chest tooltip, Stats Armour and Load rows (#1220)");
        GameUI_TestHoverArmour(-1);
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        Dress("");
        return true;
    });
}

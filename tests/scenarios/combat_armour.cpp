// combat/armour-damage (#1220): what armour does to a hit. Unarmoured, a blunt 8 lands whole (15 poise); the hide set
//   stops over a third of it and less of a slash, and stays light; the steel set is heavy (stamina x1.6) and raises the
//   poise max above hide's; taken off, the pieces go back to the bag and the blunt 8 lands whole again.
#include "scenario.h"
#include "animals.h"
#include "armour.h"
#include "combat.h"
#include "damage.h"
#include "inventory.h"
#include "player.h"
#include "playersession.h"
#include "survival.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
float Hit(DamageType t, float amount) {
    survival.health = 100.0f;
    survival.poise.value = survival.poise.max;
    survival.poise.stagger = 0.0f;
    survival.poise.immune = 0.0f;
    survival.hyperArmour = false;
    DamageEvent e; e.amount = amount; e.type = t;
    return Combat_Damage(LocalSession(), e).dealt;
}

void Dress(const char* set) {
    for (int slot = 0; slot < kArmourSlots; ++slot) Armour_TakeOff(survival.worn, inventory, (ArmourSlot)slot);
    for (const std::string& id : Armour_SetPieces(set)) { inventory.add(id, 1); Armour_Wear(survival.worn, inventory, id); }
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
        Dress("hide");
        const Resistances r = Armour_SetResist("hide");
        const float blunt = Hit(DamageType::Blunt, 8.0f);
        const float slash = Hit(DamageType::Slash, 8.0f);
        c.near("blunt through hide", blunt, 8.0 * (1.0 - r.r[(int)DamageType::Blunt]) - r.armour, 0.02);
        c.near("slash through hide", slash, 8.0 * (1.0 - r.r[(int)DamageType::Slash]) - r.armour, 0.02);
        c.gt("hide stops over a third of a blunt hit", 1.0 - blunt / 8.0, 0.33);
        c.lt("hide stops slash less than blunt", 1.0 - slash / 8.0, 1.0 - blunt / 8.0);
        c.check("hide is light", survival.loadClass == LoadClass::Light);
        return true;
    });
    s.step("steel set", 2.0, [](ScenarioCtx& c) {
        Dress("steel");
        const Resistances r = Armour_SetResist("steel");
        const float slash = Hit(DamageType::Slash, 8.0f);
        c.near("slash through steel", slash, std::max(8.0 * (1.0 - r.r[(int)DamageType::Slash]) - r.armour, 0.8), 0.02);
        c.check("steel is heavy", survival.loadClass == LoadClass::Heavy);
        c.near("stamina scale", survival.staminaScale, 1.6, 1e-3);
        c.gt("poise max above hide's", survival.poise.max, 40.0);
        return true;
    });
    s.step("take it off", 2.0, [](ScenarioCtx& c) {
        Dress("");
        c.near("blunt 8 lands whole again", Hit(DamageType::Blunt, 8.0f), 8.0, 1e-3);
        c.check("the pieces went back to the bag", inventory.count("steel_helm") == 1);
        survival.health = 100.0f;
        return true;
    });
}

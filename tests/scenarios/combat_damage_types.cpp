// combat/damage-types (#1215, combat step 1): a creature hit with each damage type. Each hit does its amount (a hornhide has
// no resistances yet, so 4 of 4) and brings its effect: heat burns, cold chills (and slows it), energy shocks (the wind-up
// interrupt), a slash heavy bleeds, a bite poisons; blunt and pierce bring none. Then a second of standing still: the burn,
// bleed and poison take health over time. Last (#1374), the player is poisoned and eats bitterroot while full: it cures.
// (#3368) A hit may also carry a second component: a slash of 4 with 2 cold on a hornhide deals 6.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "damage.h"
#include "player.h"
#include "playersession.h"
#include "survival.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
struct State { int idx = -1; uint64_t net = 0; float hpAfterHits = 0.0f, playerHp = 0.0f; } S; // (net: its stable id; an index shifts when another animal goes)

int Fresh(ScenarioCtx& c) { // a new hornhide 6 m from the start (the last one spawned)
    const Vector3 home = c.spawnDirLocal();
    const Vector3 at = Vector3Scale(home, c.field->radius + c.field->elevation(home));
    const int before = Animals_Count();
    Animals_Spawn(c.world, *c.body, "hornhide", at, 1, false, 6.0f);
    return Animals_Count() > before ? Animals_Count() - 1 : -1;
}
}

SCENARIO("combat/damage-types") {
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
    s.step("each type on a fresh hornhide", 1.0, [](ScenarioCtx& c) {
        struct Case { DamageType type; bool heavy; DamageKind kind; StatusKind want; const char* name; };
        const Case cases[] = {
            { DamageType::Blunt, false, DamageKind::Melee, StatusKind::None, "blunt" },
            { DamageType::Pierce, false, DamageKind::Melee, StatusKind::None, "pierce" },
            { DamageType::Slash, true, DamageKind::Melee, StatusKind::Bleed, "slash heavy" },
            { DamageType::Heat, false, DamageKind::Melee, StatusKind::Burn, "heat" },
            { DamageType::Cold, false, DamageKind::Melee, StatusKind::Chill, "cold" },
            { DamageType::Energy, false, DamageKind::Melee, StatusKind::Shock, "energy" },
            { DamageType::Pierce, false, DamageKind::Bite, StatusKind::Poison, "bite" },
        };
        for (const Case& k : cases) {
            const int i = Fresh(c);
            if (!c.check(std::string("a hornhide for ") + k.name, i >= 0)) continue;
            DamageEvent e; e.amount = 4.0f; e.type = k.type; e.heavy = k.heavy; e.kind = k.kind;
            float dealt = 0.0f;
            Animals_HitEvent(i, e, &dealt);
            c.near(std::string(k.name) + ": damage dealt", dealt, 4.0, 1e-4);
            const StatusState* st = Animals_Status(i);
            if (!st) { c.fail("no status"); return true; }
            bool got = false;
            switch (k.want) {
                case StatusKind::None: got = !st->any() && !st->interrupted; break;
                case StatusKind::Burn: got = st->burn > 0.0f; break;
                case StatusKind::Chill: got = st->chill > 0.0f && Status_SpeedFactor(*st) < 1.0f; break;
                case StatusKind::Bleed: got = st->bleed > 0.0f && st->bleedStacks == 1; break;
                case StatusKind::Poison: got = st->poison > 0.0f; break;
                case StatusKind::Shock: got = st->interrupted; break;
            }
            c.check(std::string(k.name) + ": brings " + StatusKind_Name(k.want), got);
        }
        // (#3368) A hornhide has no resistances, so a slash hit of 4 with a second component of 2 cold deals 6.
        { const int i = Fresh(c); if (c.check("a hornhide for the second component", i >= 0)) { DamageEvent e; e.amount = 4.0f; e.type = DamageType::Slash; e.extraAmount = 2.0f; e.extraType = DamageType::Cold; float dealt = 0.0f; Animals_HitEvent(i, e, &dealt); c.near("second component: damage dealt is the sum", dealt, 6.0, 1e-4); } }
        // One hornhide that burns, bleeds and is poisoned at once: its health falls over time.
        S.idx = Fresh(c);
        if (S.idx < 0) { c.fail("no hornhide"); return true; }
        for (DamageType t : { DamageType::Heat }) { DamageEvent e; e.amount = 1.0f; e.type = t; Animals_HitEvent(S.idx, e); }
        { DamageEvent e; e.amount = 1.0f; e.type = DamageType::Slash; e.heavy = true; Animals_HitEvent(S.idx, e); }
        { DamageEvent e; e.amount = 1.0f; e.type = DamageType::Pierce; e.kind = DamageKind::Bite; Animals_HitEvent(S.idx, e); }
        S.net = Animals_NetId(S.idx);
        S.hpAfterHits = Animals_HealthOf(S.idx);
        return true;
    });
    s.step("a second of burn, bleed and poison", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        const int i = Animals_FindNet(S.net); // (by its id: the list may have changed under the index)
        if (!c.check("the burning hornhide is still there", i >= 0, "index then " + std::to_string(S.idx) + ", animals " + std::to_string(Animals_Count()))) return true;
        c.note("simulated animals " + std::to_string(Animals_SimulatedCount()) + "; its index " + std::to_string(S.idx) + " -> " + std::to_string(i));
        const float lost = S.hpAfterHits - Animals_HealthOf(i);
        // burn 3/s + bleed 2/s + poison 1.5/s = 6.5 a second (the animal near the start simulates every step)
        c.between("health lost to effects over ~1 s", lost, 5.0, 8.5);
        return true;
    });
    // (#1374) The player is bitten: poisoned, health ticks away; bitterroot cures it, eaten even with a full stomach.
    s.step("the player is poisoned", 3.0, [](ScenarioCtx&) {
        survival.health = 100.0f;
        survival.food = 100.0f;
        Status_Apply(survival.status, StatusKind::Poison);
        S.playerHp = survival.health;
        return true;
    });
    s.step("poison takes health, bitterroot cures it", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.check("the player is poisoned", survival.status.poison > 0.0f);
        c.between("player health lost to ~1 s of poison", S.playerHp - survival.health, 0.8, 3.0);
        Inventory& inv = LocalSession().inventory;
        inv.add("bitterroot", 2);
        survival.food = 100.0f;
        c.check("eaten though full", Survival_UseItem("bitterroot"));
        c.check("the poison is cured", survival.status.poison <= 0.0f);
        c.check("one bitterroot eaten", inv.count("bitterroot") == 1, std::to_string(inv.count("bitterroot")));
        c.check("full and well: the second waits", !Survival_UseItem("bitterroot") && inv.count("bitterroot") == 1);
        return true;
    });
}

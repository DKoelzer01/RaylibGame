// elites/strike (#3355, PR C): the three elite modifiers that change what a creature's hit does to the player, read at the
// creature-hits-player site through the real game - no stubbed creature. Each step spawns one thornback next to the player,
// makes it an elite, and checks the effect the mod's numbers promise:
//   venomous  poison_chance 1.0, extra_poison_s 6: its bite leaves the player poisoned (poison > 0 s)
//   vampiric  leech 0.50: healing it is half of what the player just lost to its hit (capped at heal_cap 0.25 of max)
//   volatile  blast_dmg 0.9 heat, burn_s 4: dying near the player blasts for 0.9 x 8 heat (resistances on heat) and burns
// Nothing is despawned between steps: the player walks 60 m away and the health/status start clean, so each step's spawn is
// the only creature in reach.
#include "scenario.h"
#include "animals.h"
#include "creatures.h"
#include "player.h"
#include "survival.h"
#include "world.h"
#include "elites.h"
#include "combat.h"
#include <raymath.h>

namespace {
struct St { uint64_t net = 0; float h0 = 0.0f; bool spawned = false; } S;

Vector3 FeetLocal(ScenarioCtx& c) { return c.body->toLocal((player.position - c.world.renderOrigin).toFloat()); }

Vector3 GroundAt(ScenarioCtx& c, Vector3 near, Vector3 flat, float d) {
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(flat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}

Vector3 Flat(ScenarioCtx& c) {
    const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet), f = c.body->dirToLocal(player.forward);
    return Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
}

// The elite id whose row of elites.txt carries `key` (0: none such).
int EliteId(const char* key) {
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == key) return id;
    }
    return 0;
}

// One thornback `d` m ahead on the ground, made an elite of `key`; its net id is kept.
void SpawnElite(ScenarioCtx& c, float d, const char* key) {
    const Vector3 at = GroundAt(c, FeetLocal(c), Flat(c), d);
    Animals_Spawn(c.world, *c.body, "thornback", at, 1, false, 0.01f);
    S.net = Animals_NetId(Animals_Count() - 1);
    Animals_TestMakeElite(Animals_Count() - 1, EliteId(key));
    S.spawned = true;
    survival.health = 100.0f;
    survival.status = StatusState{};
}

// The player 60 m back along the ground, health and status clean (the next step spawns from scratch).
void MoveAway(ScenarioCtx& c) {
    const Vector3 feet = GroundAt(c, FeetLocal(c), Flat(c), 60.0f);
    player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Add(feet, Vector3Scale(Vector3Normalize(feet), 0.2f))));
    survival.health = 100.0f;
    survival.status = StatusState{};
    S.spawned = false;
}
}

SCENARIO("elites/strike") {
    s.tags = { "elites", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.step("settle, threats on", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        Animals_SetThreats(true);
        worldDifficulty = 1; // normal: x1 damage
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("venomous bites poison", 15.0, [](ScenarioCtx& c) {
        if (!S.spawned) {
            if (c.t < 0.5) return false;
            SpawnElite(c, 5.0f, "venomous");
            c.waitingFor("a venomous bite");
        }
        survival.health = std::max(survival.health, 40.0f); // stay alive: only the bite is measured
        if (survival.health < 100.0f - 0.5f) {
            c.gt("the player is poisoned by the hit", survival.status.poison, 0.0);
            S.spawned = false;
            return true;
        }
        c.waitingFor("the hit to land");
        return false;
    });
    s.step("vampiric heals", 15.0, [](ScenarioCtx& c) {
        if (!S.spawned) {
            MoveAway(c);
            SpawnElite(c, 5.0f, "vampiric");
            const int idx = Animals_FindNet(S.net);
            if (idx < 0) { c.fail("the vampiric thornback is gone"); return true; }
            DamageEvent d;
            d.amount = 15.0f;
            d.type = DamageType::Slash;
            Animals_HitEvent(idx, d, nullptr);
            S.h0 = Animals_HealthOf(idx);
            survival.health = 100.0f;
            survival.status = StatusState{};
            c.waitingFor("the bite that feeds it");
        }
        survival.health = std::max(survival.health, 40.0f);
        if (survival.health < 100.0f - 0.5f) {
            const float loss = 100.0f - survival.health;
            c.near("it heals half of what it dealt", Animals_HealthOf(Animals_FindNet(S.net)) - S.h0, 0.5 * loss, 0.6);
            S.spawned = false;
            return true;
        }
        c.waitingFor("the hit to land");
        return false;
    });
    s.step("volatile blasts a player next to it", 10.0, [](ScenarioCtx& c) {
        if (!S.spawned) {
            MoveAway(c);
            SpawnElite(c, 2.0f, "volatile");
            const int idx = Animals_FindNet(S.net);
            if (idx < 0) { c.fail("the volatile thornback is gone"); return true; }
            DamageEvent d;
            d.amount = 1000.0f;
            d.type = DamageType::Slash;
            Animals_HitEvent(idx, d, nullptr);
            c.waitingFor("the blast");
            return false;
        }
        // (a hit that kills is finished by the animals update, which then resolves the blast: wait for the death and a moment)
        static double goneAt = -1.0;
        if (Animals_FindNet(S.net) >= 0) { c.waitingFor("the volatile one to fall"); return false; }
        if (goneAt < 0.0) goneAt = c.t;
        if (c.t < goneAt + 0.3) { c.waitingFor("the blast"); return false; }
        c.between("the blast hurt the player (0.9 x 8 heat, resisted)", 100.0f - survival.health, 2.0, 9.0);
        c.gt("and burns it", survival.status.burn, 0.0);
        S.spawned = false;
        return true;
    });
}

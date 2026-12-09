// creatures/arena-squad (#3252): a group of three cave scavengers (sandbox) 12 m from a player, with the squad on.
//   The row's cap holds: at most squadtokens (1) group member is in an attack (wind-up through cooldown; a throw's
//   wind-up) at a time, while the others circle or hold. The thrower keeps throwing stones.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "creatures.h"
#include "inventory.h"
#include "player.h"
#include "playersession.h"
#include "survival.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>

namespace {
struct St { Vector3 stand{}; uint64_t net[3] = {}; int thrown0 = 0; int peakBusy = 0; int attackSteps = 0; } S;
struct St2 { uint64_t net = 0; bool winding = false; double windSeen = 0.0; } T2;

Vector3 FeetLocal(ScenarioCtx& c) { return c.body->toLocal((player.position - c.world.renderOrigin).toFloat()); }
int Idx(int k) { return Animals_FindNet(S.net[k]); }
float Dist(ScenarioCtx& c, int k) { const int i = Idx(k); return i < 0 ? -1.0f : Vector3Distance(Animals_Position(i), FeetLocal(c)); }
Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) {
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
Vector3 Flat(ScenarioCtx& c) {
    const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet), f = c.body->dirToLocal(player.forward);
    return Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
}
}

SCENARIO("creatures/arena-squad") {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.args = { "--day" }; // daylight: their sight is their own, not the dark's (a separate matter: torches light only 9 m)

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false); Animals_SetThreats(true); worldDifficulty = 1;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("the squad holds its cap", 5.0, [](ScenarioCtx& c) {
        const CreatureSpec* cs = Creature_Spec("cave_scavenger");
        c.check("cave_scavenger has a row", cs != nullptr);
        if (!cs) { c.fail("no cave_scavenger row"); return true; }
        c.check("cave_scavenger fights in a squad", cs->squad);
        c.check("cave_scavenger's squad cap is 1", cs->squadTokens == 1);
        return true;
    });
    s.step("a group of three, 12 m off", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        const Vector3 feet = FeetLocal(c), flat = Flat(c), side = Vector3Normalize(Vector3CrossProduct(flat, Vector3Normalize(feet)));
        for (int k = 0; k < 3; ++k) {
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "cave_scavenger", Ground(c, Ground(c, feet, flat, 12.0f), side, (k - 1) * 2.0f), 1, false, 0.01f);
            if (!c.check("spawned " + std::to_string(k), Animals_Count() > before)) { c.fail("no scavenger"); return true; }
            S.net[k] = Animals_NetId(Animals_Count() - 1);
        }
        for (int k = 0; k < 3; ++k) Animals_TestSetGroup(Idx(k), S.net[0], k == 0);
        S.thrown0 = Animals_ProjectilesThrown();
        S.stand = FeetLocal(c);
        survival.health = 100.0f;
        return true;
    });
    s.step("the squad holds its cap", 20.0, [](ScenarioCtx& c) {
        survival.health = std::max(survival.health, 40.0f); survival.dead = false;
        // The player holds their ground (the knockback would carry them out of the group's range).
        if (Vector3Distance(FeetLocal(c), S.stand) > 0.5f) player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Add(S.stand, Vector3Scale(Vector3Normalize(S.stand), 0.05f))));
        const int b = Animals_SquadBusy(S.net[0]);
        S.peakBusy = std::max(S.peakBusy, b);
        if (b >= 1) ++S.attackSteps;
        if (c.t < 18.0) return false;
        c.lt("most group members in an attack at once", S.peakBusy, 1.5);
        c.gt("steps with someone in an attack", S.attackSteps, 20);
        c.gt("stones thrown", Animals_ProjectilesThrown() - S.thrown0, 0.5);
        survival.health = 100.0f;
        return true;
    });
}

// creatures/thrower-flee-token (#3304): a lone thrower, 12 m off, winds up a throw; while it flees (mid wind-up) the squad
//   attack token it held is freed, so Animals_SquadBusy reads 0 again.
SCENARIO("creatures/thrower-flee-token") {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    s.args = { "--day" };

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false); Animals_SetThreats(true); worldDifficulty = 1;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("a lone thrower, 12 m off", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        const Vector3 feet = FeetLocal(c), flat = Flat(c);
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "cave_scavenger", Ground(c, feet, flat, 12.0f), 1, false, 0.01f);
        if (Animals_Count() <= before) { c.fail("no scavenger"); return true; }
        T2.net = Animals_NetId(Animals_Count() - 1);
        Animals_TestSetGroup(Animals_FindNet(T2.net), T2.net, true);
        survival.health = 100.0f;
        return true;
    });
    s.step("it winds up a throw", 20.0, [](ScenarioCtx& c) {
        survival.health = std::max(survival.health, 40.0f); survival.dead = false;
        const int b = Animals_SquadBusy(T2.net);
        c.waitingFor("the thrower's wind-up");
        if (b < 1) return false;
        const int i = Animals_FindNet(T2.net);
        Animals_TestFlee(i, FeetLocal(c), 8.0f); // it flees from the player's spot for 8 s, mid wind-up
        T2.windSeen = c.t;
        return true;
    });
    s.step("fleeing, it frees the token", 6.0, [](ScenarioCtx& c) {
        survival.health = std::max(survival.health, 40.0f); survival.dead = false;
        if (c.t < 1.5) return false;
        c.check("the thrower is alive", Animals_FindNet(T2.net) >= 0);
        c.lt("busy while it flees", Animals_SquadBusy(T2.net), 0.5);
        return true;
    });
}

// combat/creature-memory: a cave_scavenger (memory 1) loses sight of the player and searches the last seen place.
//   The player teleports ~45 m behind its facing (beyond sight, chase and hearing) without a noise. It turns alert and
//   searches toward the remembered place, then gives up after kTargetMemSearch (20 s) and stays idle.
#include "scenario.h"
#include "animals.h"
#include "player.h"
#include "survival.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>

namespace {
struct St { uint64_t net = 0; bool spawned = false; Vector3 seen{}; float d0 = 0, minD = 0; double lostAt = -1, idleAt = -1; int phase = 0; } S;

Vector3 FeetLocal(ScenarioCtx& c) { return c.body->toLocal((player.position - c.world.renderOrigin).toFloat()); }
Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) {
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
Vector3 Flat(ScenarioCtx& c) {
    const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet), f = c.body->dirToLocal(player.forward);
    return Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
}
}

SCENARIO("combat/creature-memory") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 150.0;
    s.args = { "--day" };

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false); Animals_SetThreats(true); worldDifficulty = 1;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });

    s.step("it chases", 45.0, [](ScenarioCtx& c) {
        survival.health = 100.0f;
        if (!S.spawned) {
            if (c.t < 0.5) return false;
            S.spawned = true; const Vector3 feet = FeetLocal(c), flat = Flat(c);
            Animals_Spawn(c.world, *c.body, "cave_scavenger", Ground(c, feet, flat, 8.0f), 1, false, 0.01f);
            S.net = Animals_NetId(Animals_Count() - 1); return false;
        }
        const int i = Animals_FindNet(S.net); if (i < 0) { c.fail("gone"); return true; }
        const std::string mood = Animals_MoodName(i);
        if (mood != "chase") { c.waitingFor("chase (" + mood + ")"); return false; }
        c.check("it chases", true); S.seen = FeetLocal(c);
        // placeAt once: ~45 m behind the facing (~53 m from it: beyond sight 24, chase 30, hearing 16; noise-free)
        player.placeAt(c.world, *c.body, c.body->toWorld(Ground(c, FeetLocal(c), Vector3Scale(Flat(c), -1.0f), 45.0f)));
        S.lostAt = c.T; S.d0 = S.minD = Vector3Distance(Animals_Position(i), S.seen); S.phase = 1;
        return true;
    });

    s.step("search/give up", 60.0, [](ScenarioCtx& c) {
        survival.health = 100.0f;
        const int i = Animals_FindNet(S.net); if (i < 0) { c.fail("gone"); return true; }
        const std::string mood = Animals_MoodName(i);
        S.minD = std::min(S.minD, Vector3Distance(Animals_Position(i), S.seen));
        const double el = c.T - S.lostAt; // from the loss moment, not the step start
        if (S.phase == 1) {
            if (mood == "alert") { c.check("it searches", true); S.phase = 2; return false; }
            if (el > 12.0 && mood == "idle") { c.fail("idle, not searching"); return true; }
            c.waitingFor("alert (" + mood + ")"); return false;
        }
        if (mood == "idle" && S.idleAt < 0.0) S.idleAt = el;
        if (el < 26.0) { c.waitingFor("search (" + mood + ")"); return false; }
        c.lt("walked to the place (closest m)", S.minD, S.d0 - 1.0); // 1 m margin, not a tight pin
        if (S.idleAt < 0.0) { c.fail("never gave up"); return true; }
        c.eq("gave up after (s)", S.idleAt, 20.0, 6.0);
        return true;
    });

    s.step("stays idle", 8.0, [](ScenarioCtx& c) {
        const int i = Animals_FindNet(S.net); if (i < 0) { c.fail("gone"); return true; }
        if (c.t < 4.0) { c.waitingFor("settling"); return false; }
        c.eq("still idle", std::string(Animals_MoodName(i)) == "idle" ? 1.0 : 0.0, 1.0);
        return true;
    });
}

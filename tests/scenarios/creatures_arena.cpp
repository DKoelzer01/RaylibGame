// creatures/arena-thornback and creatures/arena-thornback-old (#1223, the acceptance gate): a thornback on the creature
// brain behaves as the hostile-animal code before it did. The same arena runs twice: once on the brain (creatures.txt), once
// with RAYLIBGAME_CREATURES=0 (the old code); both must pass the same checks.
//   It charges a player standing 8 m off (inside its 12 m), telegraphs, and rams for 8 (normal difficulty) within a few
//   seconds; struck at 0.5 s after the telegraph with a 1.2 s cooldown (two hits at least 1.6 s apart). The player then
//   steps 40 m away: past its 12 m (and not angry: never hit), it stops coming.
#include "scenario.h"
#include "animals.h"
#include "creatures.h"
#include "player.h"
#include "survival.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
struct St { uint64_t net = 0; double firstHit = -1, secondHit = -1; float health0 = 100.0f; int tele0 = 0; Vector3 far{}; float dFar0 = 0.0f; } S;

Vector3 FeetLocal(ScenarioCtx& c) { return c.body->toLocal((player.position - c.world.renderOrigin).toFloat()); }

Vector3 GroundAt(ScenarioCtx& c, Vector3 near, Vector3 flat, float d) {
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(flat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}

Vector3 Flat(ScenarioCtx& c) {
    const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet), f = c.body->dirToLocal(player.forward);
    return Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
}

void Build(ScenarioDef& s, bool old) {
    s.tags = { "creatures", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    if (old) s.env = { { "RAYLIBGAME_CREATURES", "0" } };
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
    s.step("a thornback 8 m off", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        const Vector3 at = GroundAt(c, FeetLocal(c), Flat(c), 8.0f);
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "thornback", at, 1, false, 0.01f);
        if (!c.check("spawned", Animals_Count() > before)) { c.fail("no thornback"); return true; }
        S.net = Animals_NetId(Animals_Count() - 1);
        survival.health = 100.0f; survival.dead = false;
        S.health0 = survival.health;
        S.tele0 = Creature_EventCount(CreatureEvent::Telegraph);
        return true;
    });
    s.step("it charges and rams", 12.0, [](ScenarioCtx& c) {
        if (c.t > 0.8) c.grab("charge"); // (#1071) a slideshow picture, when asked for: it comes at you
        if (survival.health < S.health0 - 0.5f) {
            if (S.firstHit < 0) { S.firstHit = c.t; c.near("a ram: 8 at normal", S.health0 - survival.health, 8.0, 0.6); S.health0 = survival.health; }
            else if (S.secondHit < 0) { S.secondHit = c.t; S.health0 = survival.health; }
        }
        survival.health = std::max(survival.health, 30.0f); S.health0 = std::max(S.health0, 30.0f);
        if (S.secondHit < 0) { c.waitingFor("two rams"); return false; }
        c.lt("first ram (s after the spawn)", S.firstHit, 6.0);
        c.between("between the rams (s): wind-up 0.5 + cooldown 1.2", S.secondHit - S.firstHit, 1.6, 4.0);
        if (Creatures_On()) c.gt("telegraphs raised (creature events)", Creature_EventCount(CreatureEvent::Telegraph) - S.tele0, 1.5);
        survival.health = 100.0f;
        // Step 40 m back from it.
        const int i = Animals_FindNet(S.net);
        if (i < 0) { c.fail("the thornback is gone"); return true; }
        const Vector3 feet = FeetLocal(c), them = Animals_Position(i);
        Vector3 away = Vector3Subtract(feet, them);
        const Vector3 up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3Subtract(away, Vector3Scale(up, Vector3DotProduct(away, up))));
        S.far = GroundAt(c, feet, away, 40.0f);
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Add(S.far, Vector3Scale(Vector3Normalize(S.far), 0.2f))));
        return true;
    });
    s.step("40 m away, it stops coming", 8.0, [](ScenarioCtx& c) {
        const int i = Animals_FindNet(S.net);
        if (i < 0) { c.fail("the thornback is gone"); return true; }
        const float d = Vector3Distance(Animals_Position(i), FeetLocal(c));
        if (c.t < 1.0) { S.dFar0 = d; return false; }
        if (c.t < 5.0) return false;
        c.gt("still far after 4 s (m)", d, 25.0);
        c.gt("not closing in (m: now minus then)", d - S.dFar0, -3.0);
        c.near("no hit out there", 100.0f - survival.health, 0.0, 0.5);
        return true;
    });
}

// creatures/charge-thornback (#3250): the horn charge. 8 m off it stands winding up (the telegraph event and the wind-up
// flag a joined player gets), then rushes in and hits; a second one, side stepped during the wind-up, runs past and misses.
struct Ch { uint64_t net = 0; int tele0 = 0; Vector3 from{}; double windAt = -1; float health0 = 100.0f; bool stepped = false;
            Vector3 last{}; double lastClock = -1; float top = 0.0f; } C; // top: its fastest speed (m/s) on the sim clock

bool WindingOnWire(ScenarioCtx& c, uint64_t net) {
    std::vector<AnimalNet> sent;
    Animals_CollectNet(c.world, sent);
    for (const AnimalNet& n : sent) if (n.netId == net) return (n.flags & 4) != 0;
    return false;
}

bool SpawnCharger(ScenarioCtx& c) {
    const Vector3 at = GroundAt(c, FeetLocal(c), Flat(c), 8.0f);
    const int before = Animals_Count();
    Animals_Spawn(c.world, *c.body, "thornback", at, 1, false, 0.01f);
    if (!c.check("spawned", Animals_Count() > before)) { c.fail("no thornback"); return false; }
    C = Ch{};
    C.net = Animals_NetId(Animals_Count() - 1);
    C.tele0 = Creature_EventCount(CreatureEvent::Telegraph);
    survival.health = 100.0f; survival.dead = false;
    return true;
}

void BuildCharge(ScenarioDef& s) {
    s.tags = { "creatures", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    s.step("settle, threats on", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        Animals_SetThreats(true);
        worldDifficulty = 1;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("a thornback 8 m off", 5.0, [](ScenarioCtx& c) { if (c.t < 0.5) return false; SpawnCharger(c); return true; });
    s.step("it lowers its horns, standing", 6.0, [](ScenarioCtx& c) {
        const int i = Animals_FindNet(C.net);
        if (i < 0) { c.fail("the thornback is gone"); return true; }
        c.waitingFor("the wind-up");
        if (C.windAt < 0) {
            if (!WindingOnWire(c, C.net)) return false;
            C.windAt = c.t; C.from = Animals_Position(i);
            return false;
        }
        if (c.t - C.windAt < 0.6) return false;
        c.grab("charge-windup");
        c.check("still winding up after 0.6 s", WindingOnWire(c, C.net));
        c.lt("moved while winding up (m)", Vector3Distance(Animals_Position(i), C.from), 0.7);
        c.gt("telegraph events", Creature_EventCount(CreatureEvent::Telegraph) - C.tele0, 0.5);
        c.near("no damage yet", 100.0f - survival.health, 0.0, 0.5);
        return true;
    });
    s.step("it charges and hits", 4.0, [](ScenarioCtx& c) {
        const int i = Animals_FindNet(C.net);
        if (i < 0) { c.fail("the thornback is gone"); return true; }
        c.waitingFor("the charge's hit");
        const double clock = Animals_Clock();
        if (C.lastClock >= 0 && clock > C.lastClock) C.top = std::max(C.top, Vector3Distance(Animals_Position(i), C.last) / (float)(clock - C.lastClock));
        if (clock > C.lastClock) { C.last = Animals_Position(i); C.lastClock = clock; }
        if (survival.health > 99.5f) { c.grab("charge-rush"); return false; }
        c.near("a charge: 8 at normal", 100.0f - survival.health, 8.0, 0.6);
        c.gt("ground it covered (m)", Vector3Distance(Animals_Position(i), C.from), 4.0);
        c.gt("rush speed (m/s): only a charge is this fast (it runs at 6)", C.top, 8.0);
        Animals_Despawn(C.net);
        return true;
    });
    s.step("another one, 8 m off", 8.0, [](ScenarioCtx& c) { if (c.t < 3.0) return false; SpawnCharger(c); return true; });
    s.step("a side step, and it runs past", 8.0, [](ScenarioCtx& c) {
        const int i = Animals_FindNet(C.net);
        if (i < 0) { c.fail("the thornback is gone"); return true; }
        const bool winding = WindingOnWire(c, C.net);
        c.waitingFor("the wind-up, then the end of the charge");
        if (!C.stepped) {
            if (!winding) return false;
            C.stepped = true; C.from = Animals_Position(i);
            const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet), to = Vector3Subtract(C.from, feet);
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, to));
            const Vector3 at = GroundAt(c, feet, side, 3.5f);
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Add(at, Vector3Scale(Vector3Normalize(at), 0.2f))));
            return false;
        }
        if (winding) return false;
        c.near("the charge missed", 100.0f - survival.health, 0.0, 0.5);
        c.gt("ground it covered (m)", Vector3Distance(Animals_Position(i), C.from), 5.0);
        return true;
    });
}

// creatures/pounce-dusk-stalker: the pounce. 8 m off it crouches in its wind-up, then leaps in and hits; a second one,
// side stepped during the crouch, leaps past and misses.
struct Pn { uint64_t net = 0; int tele0 = 0; Vector3 from{}; double windAt = -1; bool stepped = false; float healthBase = 100.0f;
            Vector3 last{}; double lastClock = -1; float top = 0.0f; } P; // top: its fastest speed (m/s) on the sim clock

std::string PounceDiag(ScenarioCtx& c, int i) {
    const float dist = Vector3Distance(Animals_Position(i), FeetLocal(c));
    return "mood=" + std::string(Animals_MoodName(i)) + " dist=" + std::to_string(dist) + " winding=" +
           std::string(WindingOnWire(c, P.net) ? "1" : "0") + " crouching=" + std::string(Animals_Crouching(P.net) ? "1" : "0") +
           " health=" + std::to_string(survival.health) + " tele=" +
           std::to_string(Creature_EventCount(CreatureEvent::Telegraph) - P.tele0);
}

bool SpawnPouncer(ScenarioCtx& c) {
    const Vector3 at = GroundAt(c, FeetLocal(c), Flat(c), 8.0f);
    const int before = Animals_Count();
    Animals_Spawn(c.world, *c.body, "dusk_stalker", at, 1, false, 0.01f);
    if (!c.check("spawned", Animals_Count() > before)) { c.fail("no dusk stalker"); return false; }
    P = Pn{};
    P.net = Animals_NetId(Animals_Count() - 1);
    P.tele0 = Creature_EventCount(CreatureEvent::Telegraph);
    survival.health = 100.0f; survival.dead = false;
    survival.status = StatusState{}; // (#3250) the first bite poisoned for 10 s at 1.5/s: clear it with the health reset, or the DoT eats into healthBase during the side-step step
    return true;
}

void BuildPounce(ScenarioDef& s) {
    s.tags = { "creatures", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    s.args = { "--sun-elev", "-30" };
    s.step("settle, threats on", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        Animals_SetThreats(true);
        worldDifficulty = 1;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("a dusk stalker 8 m off", 5.0, [](ScenarioCtx& c) { if (c.t < 0.5) return false; SpawnPouncer(c); return true; });
    s.step("it crouches, standing", 30.0, [](ScenarioCtx& c) {
        const int i = Animals_FindNet(P.net);
        if (i < 0) { c.fail("gone"); return true; }
        if (P.windAt < 0) {
            if (!Animals_Crouching(P.net)) { c.waitingFor("no crouch yet: " + PounceDiag(c, i)); return false; }
            P.windAt = c.t; P.from = Animals_Position(i);
            return false;
        }
        if (c.t - P.windAt < 0.45) { c.waitingFor("no crouch yet: " + PounceDiag(c, i)); return false; }
        c.grab("pounce-windup");
        c.check("still winding up after 0.45 s", WindingOnWire(c, P.net));
        c.check("still crouching after 0.45 s", Animals_Crouching(P.net));
        c.lt("moved while crouching (m)", Vector3Distance(Animals_Position(i), P.from), 0.7);
        c.gt("telegraph events", Creature_EventCount(CreatureEvent::Telegraph) - P.tele0, 0.5);
        c.near("no damage yet", 100.0f - survival.health, 0.0, 0.5);
        return true;
    });
    s.step("it pounces and hits", 10.0, [](ScenarioCtx& c) {
        const int i = Animals_FindNet(P.net);
        if (i < 0) { c.fail("gone"); return true; }
        const double clock = Animals_Clock();
        if (P.lastClock >= 0 && clock > P.lastClock) P.top = std::max(P.top, Vector3Distance(Animals_Position(i), P.last) / (float)(clock - P.lastClock));
        if (clock > P.lastClock) { P.last = Animals_Position(i); P.lastClock = clock; }
        if (survival.health > 99.5f) { c.grab("pounce-rush"); c.waitingFor("no hit yet: " + PounceDiag(c, i) + " top=" + std::to_string(P.top)); return false; }
        if (P.top > 8.0f) c.check("no crouch during rush", !Animals_Crouching(P.net));
        c.near("a pounce: 8 at normal", 100.0f - survival.health, 8.0, 0.6);
        c.gt("ground it covered (m)", Vector3Distance(Animals_Position(i), P.from), 4.0);
        c.gt("rush speed (m/s)", P.top, 8.0);
        Animals_Despawn(P.net);
        return true;
    });
    s.step("another one, 8 m off", 8.0, [](ScenarioCtx& c) { if (c.t < 3.0) return false; SpawnPouncer(c); return true; });
    s.step("a side step, and it leaps past", 30.0, [](ScenarioCtx& c) {
        const int i = Animals_FindNet(P.net);
        if (i < 0) { c.fail("gone"); return true; }
        if (!P.stepped) {
            if (!Animals_Crouching(P.net)) { c.waitingFor("no pounce wind-up: " + PounceDiag(c, i)); return false; }
            P.stepped = true; P.healthBase = survival.health; P.from = Animals_Position(i);
            const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet), to = Vector3Subtract(P.from, feet);
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, to));
            const Vector3 at = GroundAt(c, feet, side, 3.5f);
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Add(at, Vector3Scale(Vector3Normalize(at), 0.2f))));
            return false;
        }
        const float travelled = Vector3Distance(Animals_Position(i), P.from);
        if (Animals_Crouching(P.net) || WindingOnWire(c, P.net) || travelled <= 5.0f) {
            c.waitingFor("pounce not finished: " + PounceDiag(c, i) + " travelled=" + std::to_string(travelled));
            return false;
        }
        c.check("health kept (no hit)", survival.health >= P.healthBase - 0.5f);
        c.gt("ground it covered (m)", travelled, 5.0);
        return true;
    });
}
}

SCENARIO("creatures/pounce-dusk-stalker") { BuildPounce(s); }
SCENARIO("creatures/charge-thornback") { BuildCharge(s); }
SCENARIO("creatures/arena-thornback") { Build(s, false); }
SCENARIO("creatures/arena-thornback-old") { Build(s, true); }

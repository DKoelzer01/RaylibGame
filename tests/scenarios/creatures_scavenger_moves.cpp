// creatures/scavenger-moves (#3092): a cave scavenger's attack picker chooses the configured moves.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "creatures.h"
#include "player.h"
#include "survival.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
struct St { Vector3 stand{}; uint64_t net = 0; } S;

Vector3 FeetLocal(ScenarioCtx& c) { return c.body->toLocal((player.position - c.world.renderOrigin).toFloat()); }
int Idx() { return Animals_FindNet(S.net); }
Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) {
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// The view follows the scavenger (the capture shows its moves; it also keeps the swing-aim test-free).
void Face(ScenarioCtx& c, int i) {
    if (i < 0) return;
    const Vector3 d = Vector3Subtract(Animals_Position(i), FeetLocal(c));
    if (Vector3Length(d) > 0.3f) player.forward = c.body->dirToWorld(Vector3Normalize(d));
}
Vector3 Flat(ScenarioCtx& c) {
    const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet), f = c.body->dirToLocal(player.forward);
    return Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
}
}

SCENARIO("creatures/scavenger-moves") {
    s.tags = { "creatures" };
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

    s.step("all moves", 60.0, [](ScenarioCtx& c) {
        static bool started = false;
        if (!started) {
            started = true;
            std::string err;
            const std::string P = "cave_scavenger | scavenger | aggro=territorial firesafe=0 range=16 chase=30 angry=25 sight=24 darksight=0.6 hearing=16 damage=1 reach=1.6 windup=0.5 cooldown=1.3 knock=0 type=slash habitat=mouth depth=0-25 dark=1 cap=3 ";
            if (!c.check("the test row parses", Creatures_TestAdd(P + "mv_light=1 mv_circle=1 mv_back=1 mv_heavy=1 mv_feint=1 feintgap=0.7", &err), err)) {
                c.fail(err);
                return true;
            }
            S.stand = FeetLocal(c);
            const Vector3 feet = FeetLocal(c), flat = Flat(c);
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "cave_scavenger", Ground(c, feet, flat, 4.0f), 1, false, 0.01f);
            if (!c.check("spawned", Animals_Count() > before)) { c.fail("no scavenger"); return true; }
            S.net = Animals_NetId(Animals_Count() - 1);
            return false;
        }

        survival.health = 100.0f;
        survival.dead = false;
        if (Vector3Distance(FeetLocal(c), S.stand) > 0.5f) {
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Add(S.stand, Vector3Scale(Vector3Normalize(S.stand), 0.05f))));
        }

        const int i = Idx();
        if (i < 0) { c.fail("the scavenger is gone"); return true; }
        Face(c, i);

        static int base[6] = {};
        static bool recorded = false;
        if (!recorded) {
            recorded = true;
            for (int k = 0; k < 6; ++k) base[k] = Animals_MovesPicked(k);
        }

        std::string missing;
        for (int k = 1; k <= 5; ++k) {
            if (Animals_MovesPicked(k) <= base[k]) {
                if (!missing.empty()) missing += ", ";
                missing += Move_Name((MoveKind)k);
            }
        }
        if (!missing.empty()) {
            c.waitingFor("move " + missing);
            return false;
        }

        c.check("every move happened", true);
        DamageEvent e;
        e.amount = 999.0f;
        Animals_HitEvent(i, e);
        return true;
    });

    s.step("the weights decide the mix", 30.0, [](ScenarioCtx& c) {
        static bool started = false;
        if (!started) {
            started = true;
            std::string err;
            const std::string P = "cave_scavenger | scavenger | aggro=territorial firesafe=0 range=16 chase=30 angry=25 sight=24 darksight=0.6 hearing=16 damage=1 reach=1.6 windup=0.5 cooldown=1.3 knock=0 type=slash habitat=mouth depth=0-25 dark=1 cap=3 ";
            if (!c.check("the test row parses", Creatures_TestAdd(P + "mv_light=1 mv_circle=1 mv_back=0 mv_heavy=0 mv_feint=0", &err), err)) {
                c.fail(err);
                return true;
            }
            S.stand = FeetLocal(c);
            const Vector3 feet = FeetLocal(c), flat = Flat(c);
            const int before = Animals_Count();
            Animals_Spawn(c.world, *c.body, "cave_scavenger", Ground(c, feet, flat, 4.0f), 1, false, 0.01f);
            if (!c.check("spawned", Animals_Count() > before)) { c.fail("no scavenger"); return true; }
            S.net = Animals_NetId(Animals_Count() - 1);
            return false;
        }

        survival.health = 100.0f;
        survival.dead = false;
        if (Vector3Distance(FeetLocal(c), S.stand) > 0.5f) {
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Add(S.stand, Vector3Scale(Vector3Normalize(S.stand), 0.05f))));
        }

        static int base[6] = {};
        static bool recorded = false;
        if (!recorded) {
            recorded = true;
            for (int k = 0; k < 6; ++k) base[k] = Animals_MovesPicked(k);
        }

        Face(c, Idx());
        if (c.t < 20.0) return false;

        const int i = Idx();
        if (i >= 0) {
            DamageEvent e;
            e.amount = 999.0f;
            Animals_HitEvent(i, e);
        }

        c.eq("no heavy with weight 0", Animals_MovesPicked(4) - base[4], 0);
        c.eq("no feint with weight 0", Animals_MovesPicked(5) - base[5], 0);
        c.eq("no back-off with weight 0", Animals_MovesPicked(3) - base[3], 0);
        c.gt("circled", Animals_MovesPicked(2) - base[2], 0.5);
        c.gt("light attacks", Animals_MovesPicked(1) - base[1], 0.5);
        return true;
    });
}

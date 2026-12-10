// ui/damage-numbers (#3388): the floating combat numbers. A hit on a hornhide leaves one number carrying both components
// (a slash of 6 with 4 heat on it deals 10: the entry shows 6 and 4, extraType Heat, and the two add up to the damage dealt);
// a crit number carries the crit flag; a number on the player carries taken. The setting only hides them: with it off the
// spawns still count. The camera frames the hit for the last second so the recording shows the fade.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "damage.h"
#include "damagenumbers.h"
#include "menus.h"
#include "player.h"
#include "playersession.h"
#include "world.h"
#include <raymath.h>

namespace {
struct State { uint64_t net = 0; Vector3 p{}; int spawned0 = 0; bool hit = false, crit = false, taken = false; } S; // (net: its stable id, an index shifts when another animal goes)

int Fresh(ScenarioCtx& c) { // a new hornhide 6 m from the start (the last one spawned)
    const Vector3 home = c.spawnDirLocal();
    const Vector3 at = Vector3Scale(home, c.field->radius + c.field->elevation(home));
    const int before = Animals_Count();
    Animals_Spawn(c.world, *c.body, "hornhide", at, 1, false, 6.0f);
    return Animals_Count() > before ? Animals_Count() - 1 : -1;
}
}

SCENARIO("ui/damage-numbers") {
    s.tags = { "ui", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.needsRender = true;
    s.args = { "--day" }; // daylight: the recording has to show colours over a lit creature
    s.timeout = 60.0;

    // The player stands at the start: animals are simulated only near a player (a bench camera in the air is none).
    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("place", 5.0, [](ScenarioCtx& c) {
        DamageNumbers_Reset();
        const int idx = Fresh(c);
        if (!c.check("a hornhide for the numbers", idx >= 0)) return true;
        S.net = Animals_NetId(idx);
        S.p = Animals_Position(idx); // body-local, centre-ish: where the number sits
        return true;
    });
    s.step("numbers", 10.0, [](ScenarioCtx& c) {
        const Vector3 u = Vector3Normalize(S.p);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(u, Vector3{ 0, 1, 0 }));
        const Vector3 eye = Vector3Add(Vector3Add(S.p, Vector3Scale(side, 5.0f)), Vector3Scale(u, 1.2f)); // 5 m to the side, 1.2 m up
        const Vector3 aim = Vector3Add(S.p, Vector3Scale(u, 0.7f));
        c.camera(eye, aim, u);
        if (c.t >= 0.4 && !S.hit) { // a hit: one number with both components
            S.hit = true;
            S.spawned0 = DamageNumbers_Spawned();
            DamageEvent e; e.amount = 6.0f; e.type = DamageType::Slash; e.extraAmount = 4.0f; e.extraType = DamageType::Heat;
            float dealt = 0.0f;
            const int i = Animals_FindNet(S.net);
            if (i >= 0) Animals_HitEvent(i, e, &dealt);
            else dealt = 10.0f; // (it died or moved: the hit still shows what it would have dealt)
            DamageNumbers_FromHit(c.body->netId, DVec3(Vector3Add(S.p, Vector3Scale(u, 1.0f))), c.body->dirToWorld(u), e, dealt, false, false);
            c.eq("the hit left one number", DamageNumbers_Spawned(), S.spawned0 + 1);
            const DamageNumber* dn = nullptr;
            for (int k = 0; k < kDamageNumberRing; ++k) {
                const DamageNumber* q = DamageNumbers_At(k);
                if (q && q->used && q->type == DamageType::Slash && q->extra > 0.0f) dn = q;
            }
            if (!c.check("the slash number with its second component is there", dn != nullptr)) return true;
            c.check("its second component is heat", dn->extraType == DamageType::Heat);
            c.near("the two components add up to the damage dealt", dn->value + dn->extra, dealt, 1e-3);
        }
        if (c.t >= 0.55 && !S.crit) { // a crit: the crit flag, its own type
            S.crit = true;
            DamageNumbers_Spawn(c.body->netId, DVec3(Vector3Add(S.p, Vector3Scale(u, 1.5f))), c.body->dirToWorld(Vector3{ 0, 1, 0 }), 9.0f, DamageType::Cold, 0.0f, DamageType::Heat, true, false);
            bool got = false;
            for (int k = 0; k < kDamageNumberRing; ++k) {
                const DamageNumber* q = DamageNumbers_At(k);
                if (q && q->used && q->crit && q->type == DamageType::Cold) got = true;
            }
            c.check("the crit number carries the crit flag", got);
        }
        if (c.t >= 0.7 && !S.taken) { // a number on the player: taken
            S.taken = true;
            // The camera flies here, not the player: the number sits in front of the camera, where a player's own would be.
            const Vector3 ahead = Vector3Add(eye, Vector3Scale(Vector3Normalize(Vector3Subtract(aim, eye)), 1.5f));
            DamageNumbers_Spawn(c.body->netId, DVec3(ahead), c.body->dirToWorld(u), 3.0f, DamageType::Pierce, 0.0f, DamageType::Heat, false, true);
            bool got = false;
            for (int k = 0; k < kDamageNumberRing; ++k) {
                const DamageNumber* q = DamageNumbers_At(k);
                if (q && q->used && q->taken) got = true;
            }
            c.check("the player's number is marked taken", got);
        }
        return c.t >= 1.7; // (past the 0.8 s life: the recording shows the fade)
    });
    s.step("setting off", 3.0, [](ScenarioCtx& c) {
        settings.damageNumbers = false;
        const int n = DamageNumbers_Spawned();
        DamageNumbers_Spawn(0, DVec3(), Vector3{ 0, 1, 0 }, 1.0f, DamageType::Blunt, 0.0f, DamageType::Heat, false, false);
        c.check("spawns still count with the setting off", DamageNumbers_Spawned() == n + 1);
        settings.damageNumbers = true;
        return true;
    });
}

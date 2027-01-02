// combat/crit-numbers (#3356): the floating numbers of a critical hit. A bronze sword copy with no crit affix never crits,
// so its number carries no crit flag; the same copy with crit_chance / crit_dmg at the tier max crits within a few swings and
// its number carries the flag. Both numbers sit on the same hornhide, 1.2 m apart, so one frame shows the difference.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "composed.h"
#include "damage.h"
#include "damagenumbers.h"
#include "itemdata.h"
#include "melee.h"
#include "menus.h"
#include "player.h"
#include "playersession.h"
#include "world.h"
#include <raymath.h>

namespace {
struct State { uint64_t net = 0; Vector3 p{}; bool hit = false, crit = false, plainSeen = false; } S; // (net: its stable id, an index shifts when another animal goes)

int Fresh(ScenarioCtx& c) { // a new hornhide 6 m from the start (the last one spawned)
    const Vector3 home = c.spawnDirLocal();
    const Vector3 at = Vector3Scale(home, c.field->radius + c.field->elevation(home));
    const int before = Animals_Count();
    Animals_Spawn(c.world, *c.body, "hornhide", at, 1, false, 6.0f);
    return Animals_Count() > before ? Animals_Count() - 1 : -1;
}
}

SCENARIO("combat/crit-numbers") {
    s.tags = { "ui", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" }; // daylight: the recording has to show colours over a lit creature
    s.timeout = 60.0;

    // The player stands at the start: animals are simulated only near a player (a bench camera in the air is none).
    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        Composed_Load(); // the sword copy's record needs the class and material tables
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
        if (c.t >= 0.4 && !S.hit) { // a plain hit: no crit affix, no crit
            S.hit = true;
            const DamageEvent plain = Weapon_HitEvent("weapon_sword", Composed_MakeData("bronze"));
            float dealt = 0.0f;
            const int i = Animals_FindNet(S.net);
            if (i >= 0) Animals_HitEvent(i, plain, &dealt);
            DamageNumbers_FromHit(c.body->netId, DVec3(S.p + u * 1.0f - side * 0.6f), c.body->dirToWorld(u), plain, dealt, plain.crit, false);
            c.note(TextFormat("plain hit: amount %.2f dealt %.2f type %d damageNumbers %d", plain.amount, dealt, (int)plain.type, (int)settings.damageNumbers));
            for (int k = 0; k < kDamageNumberRing; ++k) { // (scan now, in this invocation: the number's 0.8 s real-time life can end before the next sim-time gate on a loaded runner)
                const DamageNumber* q = DamageNumbers_At(k);
                if (q && q->used && !q->crit && q->type == DamageType::Slash) S.plainSeen = true;
            }
            c.check("a plain hit is not a crit", !plain.crit);
        }
        if (c.t >= 0.7 && !S.crit) { // a crit: the copy's crit_chance / crit_dmg at the tier max
            S.crit = true;
            const std::string copy = ItemData::Set(Composed_MakeData("bronze"), "a", "crit_chance:50000,crit_dmg:50000");
            Crit_Seed(1);
            DamageEvent e;
            for (int n = 0; n < 500; ++n) { e = Weapon_HitEvent("weapon_sword", copy); if (e.crit) break; }
            c.check("the crit copy crits within 500 swings", e.crit);
            float dealt = 0.0f;
            const int i = Animals_FindNet(S.net);
            if (i >= 0) Animals_HitEvent(i, e, &dealt);
            DamageNumbers_FromHit(c.body->netId, DVec3(S.p + u * 1.0f + side * 0.6f), c.body->dirToWorld(u), e, dealt, e.crit, false);
            bool gotCrit = false;
            for (int k = 0; k < kDamageNumberRing; ++k) {
                const DamageNumber* q = DamageNumbers_At(k);
                if (!q || !q->used) continue;
                if (q->crit) gotCrit = true;
            }
            c.check("the crit number carries the crit flag", gotCrit);
            c.check("the plain number does not", S.plainSeen);
        }
        return c.t >= 1.7; // (past the 0.8 s life: the recording shows the fade)
    });
}

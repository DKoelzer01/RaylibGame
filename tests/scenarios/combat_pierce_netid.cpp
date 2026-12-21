// combat/pierce-netid (#3558): a piercing shot must not fly through a creature twice, nor miss the one a kill shifted
// down the list. Two hornhides stand in a line 5 m apart; a pierce-2 bolt kills the first, which shifts the second's list
// index one place down into the slot the bolt already carries as passed, so the second is found by net id and hit once.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "player.h"
#include "projectiles.h"
#include "world.h"
#include <raymath.h>

namespace {
uint64_t netA = 0, netB = 0; // the two hornhides' stable ids (an index shifts when the first one dies)
int hitsA = 0, hitsB = 0;
Vector3 aAt{}, face{};       // aAt: the first one's feet; face: the direction from A to B
bool placed = false, shot = false;

// Listener 1: a creature hit is one hit on whichever hornhide it is, found by net id; 1000 kills A, 1 leaves B alive.
ProjNext PierceHit(const ProjHit& h) {
    if (h.what != ProjEvent::Creature || h.creature < 0) return ProjNext::Stop;
    const uint64_t id = Animals_NetId(h.creature);
    if (id != netA && id != netB) return ProjNext::Continue;
    if (id == netA) ++hitsA; else ++hitsB;
    DamageEvent e;
    e.amount = (id == netA ? 1000.0f : 1.0f);
    e.kind = DamageKind::Other;
    Animals_HitEvent(h.creature, e);
    return h.pierceLeft > 0 ? ProjNext::Continue : ProjNext::Stop;
}

// A body-local ground point `d` m ahead of the player's feet, along the ground and not uphill of the look direction.
Vector3 GroundAhead(ScenarioCtx& c, float d) {
    const Vector3 feet = c.body->toLocalD(player.position).toFloat();
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 f = c.body->dirToLocal(player.forward);
    const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
    const Vector3 dir = Vector3Normalize(Vector3Add(feet, Vector3Scale(flat, d)));
    face = Vector3Normalize(Vector3Subtract(f, Vector3Scale(dir, Vector3DotProduct(f, dir))));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
}

SCENARIO("combat/pierce-netid") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("two hornhides pinned in a line", 5.0, [](ScenarioCtx& c) {
        if (placed) return true;
        aAt = GroundAhead(c, 6.0f);
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "hornhide", aAt, 1, false, 0.01f);
        if (Animals_Count() == before) c.fail("no hornhide");
        netA = Animals_NetId(Animals_Count() - 1);
        const Vector3 bAt = Vector3Add(aAt, Vector3Scale(face, 5.0f));
        Animals_Spawn(c.world, *c.body, "hornhide", bAt, 1, false, 0.01f);
        netB = Animals_NetId(Animals_Count() - 1);
        placed = netA != 0 && netB != 0;
        Projectiles_SetListener(1, PierceHit);
        return placed;
    });
    s.step("a pierce-2 bolt kills the first, reaches the second once", 10.0, [](ScenarioCtx& c) {
        // Pin every frame by net id: Animals_TestPin's index does not survive the first death's list shift.
        const int ia = Animals_FindNet(netA), ib = Animals_FindNet(netB);
        if (ia >= 0) Animals_TestPin(ia, aAt, face);
        if (ib >= 0) Animals_TestPin(ib, Vector3Add(aAt, Vector3Scale(face, 5.0f)), face);
        if (!shot) {
            if (c.t < 0.5) return false; // let the pins take hold before the shot
            shot = true;
            ProjSpawn sh;
            sh.body = c.body->netId;
            sh.pos = DVec3(Vector3Add(Vector3Add(aAt, Vector3Scale(Vector3Normalize(aAt), 0.6f)), Vector3Scale(face, -1.2f)));
            sh.vel = Vector3Scale(face, 20.0f);
            sh.kind = ProjKind::Stone;
            sh.listener = 1;
            sh.targets = kProjHitsCreatures;
            sh.pierce = 2;
            sh.gravityScale = 0.0f; // straight along the ground: the bolt flies through A to B
            Projectiles_Spawn(sh);
        }
        c.waitingFor("the bolt past the second hornhide");
        if (c.t < 2.0) return false;
        const int ia2 = Animals_FindNet(netA), ib2 = Animals_FindNet(netB);
        if (ia2 >= 0) Animals_TestPin(ia2, aAt, face);
        if (ib2 >= 0) Animals_TestPin(ib2, Vector3Add(aAt, Vector3Scale(face, 5.0f)), face);
        c.eq("the first hornhide was hit once", (double)hitsA, 1.0);
        c.eq("the second hornhide was hit exactly once", (double)hitsB, 1.0);
        c.eq("the first hornhide is dead", (double)(Animals_FindNet(netA) >= 0), 0.0);
        c.eq("the second hornhide is alive", (double)(Animals_FindNet(netB) >= 0), 1.0);
        return true;
    });
}

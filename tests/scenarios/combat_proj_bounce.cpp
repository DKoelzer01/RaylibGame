// combat/proj-bounce (#2786): a shot whose listener answers Bounce mirrors off the ground and flies on while it has bounces;
// ProjHit carries the surface normal and the spawn's tag.
#include "scenario.h"
#include "player.h"
#include "projectiles.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>

namespace {
uint32_t shot = 0;
int hits = 0;
float normalUp = -2.0f;
int firstLeft = -1, secondLeft = -1;
uint32_t tagSeen = 0;
Vector3 spawnUp{};
DVec3 Feet(ScenarioCtx& c) { return c.body->toLocalD(player.position); }
Vector3 UpAt(ScenarioCtx& c) { return Vector3Normalize(Feet(c).toFloat()); }
ProjNext OnHit(const ProjHit& h) {
    if (h.what != ProjEvent::Terrain || h.id != shot) return ProjNext::Stop;
    ++hits;
    if (hits == 1) { normalUp = Vector3DotProduct(h.normal, spawnUp); firstLeft = h.bouncesLeft; tagSeen = h.tag; }
    else if (hits == 2) secondLeft = h.bouncesLeft;
    return ProjNext::Bounce;
}
}

SCENARIO("combat/proj-bounce") {
    s.tags = { "combat", "magic", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    s.step("stand at the start", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("a bouncing shot straight down", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        spawnUp = UpAt(c);
        Projectiles_SetListener(9, OnHit);
        ProjSpawn s;
        s.body = c.body->netId; s.pos = Feet(c) + DVec3(Vector3Scale(spawnUp, 1.6f)); s.vel = Vector3Scale(spawnUp, -20.0f);
        s.kind = ProjKind::Stone; s.listener = 9; s.targets = 0; s.bounces = 1; s.tag = 0xB0B;
        shot = Projectiles_Spawn(s);
        return true;
    });
    s.step("it bounced and flies on", 3.0, [](ScenarioCtx& c) {
        c.waitingFor("the first ground hit");
        if (hits < 1) return false;
        c.gt("hit normal faces up", normalUp, 0.7);
        c.eq("one bounce left at the first hit", firstLeft, 1);
        c.eq("the tag comes back", (int)tagSeen, 0xB0B);
        DVec3 at;
        c.check("the shot lives after the bounce", Projectiles_Where(shot, at));
        return true;
    });
    s.step("the second hit ends it", 10.0, [](ScenarioCtx& c) {
        c.waitingFor("the second ground hit");
        if (hits < 2) return false;
        c.eq("no bounces left at the second hit", secondLeft, 0);
        DVec3 at;
        c.check("the shot ended", !Projectiles_Where(shot, at));
        return true;
    });
}

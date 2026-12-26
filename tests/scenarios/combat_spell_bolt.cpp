// combat/spell-bolt (#2711, spell phase 2 C0): the projectile core's caster skip and the bolt look. Seed 42 starts at night;
// the player stands on foot at the start. A spell bolt shot straight down from the eye hits its caster unless it carries
// skipSession 0 (the local player): then it flies through to the ground. Then fire and frost bolts cross the view (glowing,
// each with a local light and, #2770, a trail).
#include "scenario.h"
#include "locallights.h"
#include "player.h"
#include "projectiles.h"
#include "scene.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>

namespace {
int playerHits = 0, terrainHits = 0;
ProjKind fire = ProjKind::Stone, frost = ProjKind::Stone;
DVec3 Feet(ScenarioCtx& c) { return c.body->toLocalD(player.position); }
Vector3 UpAt(ScenarioCtx& c) { return Vector3Normalize(Feet(c).toFloat()); }
// A spell bolt (listener 1: spells; none is set, so a hit just stops it) from `from` at `vel`, body-local.
void Shoot(ScenarioCtx& c, ProjKind kind, const DVec3& from, Vector3 vel, uint32_t skip) {
    ProjSpawn s;
    s.body = c.body->netId; s.pos = from; s.vel = vel; s.kind = kind;
    s.listener = 1; s.targets = kProjHitsPlayers | kProjHitsCreatures; s.skipSession = skip;
    Projectiles_Spawn(s);
}
// Level ahead of the player, body-local (the camera's forward with the up part taken out).
Vector3 Ahead(ScenarioCtx& c) {
    const Vector3 eye = (player.position - c.world.renderOrigin).toFloat();
    const Vector3 f = Vector3Normalize(Vector3Subtract(player.forward, Vector3Scale(player.up, Vector3DotProduct(player.forward, player.up))));
    return Vector3Normalize(Vector3Subtract(c.body->toLocal(Vector3Add(eye, f)), c.body->toLocal(eye)));
}
}

SCENARIO("combat/spell-bolt") {
    s.tags = { "combat", "magic", "visual", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 120.0;
    // (#5786) Timed out on llvmpipe, likely rendering cost: min preset, half render scale and minimal shadows.
    // No check here judges the picture's quality.
    s.env = { { "RAYLIBGAME_SETTINGS", "min" }, { "RAYLIBGAME_RENDER_SCALE", "50" } };
    s.step("stand at the start", 30.0, [](ScenarioCtx& c) {
        Scene_SetShadowsMinimal(true); // (RAYLIBGAME_SHADOWS_MINIMAL does not take from a scenario)
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        c.check("the bolt rows load with the bolt look", Proj_KindNamed("spell_bolt_fire", fire) && Proj_KindNamed("spell_bolt_frost", frost)
                && Proj_Kind(fire).look == ProjLook::Bolt);
        return true;
    });
    s.step("a bolt from the eye skips its caster", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false; // (settled on the ground)
        playerHits = Projectiles_Events(ProjEvent::Player);
        terrainHits = Projectiles_Events(ProjEvent::Terrain);
        Shoot(c, fire, Feet(c) + DVec3(Vector3Scale(UpAt(c), 1.6f)), Vector3Scale(UpAt(c), -20.0f), 0);
        return true;
    });
    s.step("it reached the ground", 3.0, [](ScenarioCtx& c) {
        c.waitingFor("the bolt's terrain hit");
        if (Projectiles_Events(ProjEvent::Terrain) == terrainHits) return false;
        c.eq("no player hit", Projectiles_Events(ProjEvent::Player) - playerHits, 0);
        return true;
    });
    s.step("without the skip it hits its caster", 3.0, [](ScenarioCtx& c) {
        static bool shot = false;
        if (!shot) { shot = true; playerHits = Projectiles_Events(ProjEvent::Player); Shoot(c, fire, Feet(c) + DVec3(Vector3Scale(UpAt(c), 1.6f)), Vector3Scale(UpAt(c), -20.0f), 0xFFFFFFFFu); }
        c.waitingFor("a player hit");
        return Projectiles_Events(ProjEvent::Player) > playerHits;
    });
    s.step("fire and frost bolts cross the view", 6.0, [](ScenarioCtx& c) {
        static int fired = 0;
        const Vector3 up = UpAt(c), f = Ahead(c), side = Vector3CrossProduct(f, up);
        // (#5748) The 1.2 m start was inside the terrain: every bolt died on terrain at spawn. Pick once the
        // smallest start height (both parities) whose whole 12 m straight path is air, probed with the field's
        // density; keep the direction (side 8, up 1) and the 8 m ahead / 6 m side geometry.
        static float startH = -1.0f;
        if (startH < 0.0f) {
            if (!c.field || !c.body) { c.fail("spell-bolt: no planet field to probe a clear bolt path"); return true; }
            const Vector3 vel = Vector3Add(Vector3Scale(side, 8.0f), Vector3Scale(up, 1.0f));
            const Vector3 dir = Vector3Normalize(vel);
            const Vector3 base = Vector3Add(Feet(c).toFloat(), Vector3Add(Vector3Scale(f, 8.0f), Vector3Scale(side, -6.0f)));
            auto clear = [&](float h) {
                for (float d = 0.0f; d <= 12.0f + 1e-4f; d += 0.25f)
                    if (c.field->density(Vector3Add(Vector3Add(base, Vector3Scale(up, h)), Vector3Scale(dir, d)), nullptr) >= ISO_LEVEL) return false;
                return true;
            };
            for (float h = 1.2f; h <= 20.0f + 1e-4f; h += 0.25f)
                if (clear(h) && clear(h + 0.3f)) { startH = h; break; }
            if (startH < 0.0f) { c.fail("spell-bolt: no clear bolt path: no start height up to 20 m keeps the 12 m path in air"); return true; }
            c.note("spell-bolt: clear bolt path at start height " + std::to_string(startH) + " m (both parities, 12 m probed)");
        }
        // From 8 m ahead and 6 m to one side, across to the other, startH up: in view the whole way.
        if (fired < 6 && c.t > 0.5 * fired) {
            const DVec3 from = Feet(c) + DVec3(Vector3Add(Vector3Add(Vector3Scale(f, 8.0f), Vector3Scale(side, -6.0f)), Vector3Scale(up, startH + 0.3f * (fired % 2))));
            Shoot(c, fired % 2 ? frost : fire, from, Vector3Add(Vector3Scale(side, 8.0f), Vector3Scale(up, 1.0f)), 0);
            ++fired;
        }
        static int mostLights = 0; // (the light count the frame after a bolt is in view; the night start has no other lights)
        mostLights = std::max(mostLights, LocalLights_Count());
        static int mostTrails = 0; // (#2770) spellfx.txt `trail` rows: a ribbon behind each bolt in view
        mostTrails = std::max(mostTrails, Projectiles_TrailsDrawn());
        if (fired < 6 || c.t < 4.0) return false;
        c.gt("bolt lights uploaded while they flew", mostLights, 0.5);
        c.gt("bolt trails drawn while they flew", mostTrails, 0.5);
        return true;
    });
}

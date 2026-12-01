// visual/art-shade (#2863): the shade (#2496), a humanoid species, drawn by its own .glb on the avatar's rig (models.txt
// "creature:shade", AvatarState::model) instead of the player's suit: a translucent robe ("ghost", alpha-blended), glowing
// eyes and core ("glow"). One shade 10 m out, held in profile, 6 m from the camera. Sandbox, day.
// Shots: art_shade_rest (held at rest), art_shade (released for 1.5 s: it comes for the player, walking).
#include "scenario.h"
#include "animals.h"
#include "artdraw.h"
#include "artregistry.h"
#include "player.h"
#include "world.h"
#include <raymath.h>

namespace {
uint64_t net = 0;
Vector3 spot{}, side{}, away{}, up{};

Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// 6 m back from the shade and 1.4 m up, aimed at its chest.
void Look(ScenarioCtx& c) {
    const Vector3 at = Vector3Add(spot, Vector3Scale(up, 0.9f));
    c.camera(Vector3Add(Vector3Add(at, Vector3Scale(away, -6.0f)), Vector3Scale(up, 0.5f)), at, up);
}
}

SCENARIO("visual/art-shade") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("a shade", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        player.flyMode = false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        side = Vector3CrossProduct(away, up);
        spot = Ground(c, feet, away, 10.0f);
        Animals_Spawn(c.world, *c.body, "shade", spot, 1, false, 0.01f);
        const int i = Animals_Nearest(spot, 1.0f);
        if (i < 0) { c.fail("no shade spawned"); return true; }
        net = Animals_NetId(i);
        Animals_TestPin(i, spot, side);
        Look(c);
        return true;
    });
    s.step("its model loads and draws, at rest", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the shade's model loaded and drawn");
        Look(c);
        const int i = Animals_FindNet(net);
        if (i < 0) { c.fail("the shade is gone"); return true; }
        Animals_TestPin(i, spot, side);
        const auto m = art::ArtModelFor("creature:shade");
        if (!m || ArtDraw_LastCount() < 1 || c.t < 2.0) return false;
        c.check("creature:shade has a model", m != nullptr);
        c.check("its robe material \"ghost\"", m->materialIndex("ghost") >= 0);
        c.check("its glow material \"glow\"", m->materialIndex("glow") >= 0);
        c.check("the avatar's walk clip", art::ClipFor(*m, nullptr, "walk") >= 0);
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_shade_rest", 100.0);
        return true;
    });
    s.step("released", 10.0, [](ScenarioCtx& c) {
        Look(c);
        c.waitingFor("1.5 s of its own");
        if (c.t < 1.5) return false;
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_shade", 100.0);
        return true;
    });
}

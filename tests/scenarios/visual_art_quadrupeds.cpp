// visual/art-quadrupeds (#2625, #2632): every quadruped species with a .glb (models.txt "creature:<id>"), side by side:
// woolback, plains runner, hornhide, thornback, dusk stalker, 2.4 m apart in a row 14 m from the start, facing along the
// row so the camera (the player, 13 m back: past the thornback's 12 m charge range) sees them in profile. Sandbox, day.
// Shots: art_quadrupeds_rest (each held at rest: the rest clip lays the body on the ground, legs folded under, #2632),
// then art_quadrupeds (released for 1.5 s: standing, grazing or walking as their AI picks; the plains runner, wild, may
// bolt from the player).
#include "scenario.h"
#include "animals.h"
#include "artdraw.h"
#include "artregistry.h"
#include "player.h"
#include "world.h"
#include <raymath.h>

namespace {
const char* const kSpecies[] = { "woolback", "plains_runner", "hornhide", "thornback", "dusk_stalker" };
constexpr int kCount = 5;
uint64_t net[kCount] = {};
Vector3 spot[kCount] = {}, side{}, away{}, up{};

Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// 13 m back from the row and 2.5 m up, aimed 1.5 m past its middle along the row: the row sits left of the minimap.
void Look(ScenarioCtx& c) {
    const Vector3 mid = Vector3Add(Vector3Add(spot[kCount / 2], Vector3Scale(up, 0.6f)), Vector3Scale(side, 1.5f));
    c.camera(Vector3Add(Vector3Add(spot[kCount / 2], Vector3Scale(away, -13.0f)), Vector3Scale(up, 2.5f)), mid, up);
}
bool Pin(ScenarioCtx& c) { // each at its spot, in profile, at rest (Animals_TestPin)
    for (int k = 0; k < kCount; ++k) {
        const int i = Animals_FindNet(net[k]);
        if (i < 0) { c.fail(TextFormat("the %s is gone", kSpecies[k])); return false; }
        Animals_TestPin(i, spot[k], side);
    }
    return true;
}
}

SCENARIO("visual/art-quadrupeds") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("five species in a row", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        player.flyMode = false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        side = Vector3CrossProduct(away, up);
        const Vector3 centre = Ground(c, feet, away, 14.0f);
        for (int k = 0; k < kCount; ++k) {
            spot[k] = Ground(c, centre, side, 2.4f * (float)(k - kCount / 2));
            Animals_Spawn(c.world, *c.body, kSpecies[k], spot[k], 1, false, 0.01f);
            const int i = Animals_Nearest(spot[k], 1.5f);
            if (i < 0) { c.fail(TextFormat("no %s spawned", kSpecies[k])); return true; }
            net[k] = Animals_NetId(i);
        }
        Pin(c);
        Look(c);
        return true;
    });
    s.step("their models load and draw, at rest", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("every creature:<id> loaded and drawn");
        Look(c);
        if (!Pin(c)) return true; // each frame: the rest state, eased in over 0.3 s
        for (const char* id : kSpecies) if (!art::ArtModelFor(std::string("creature:") + id)) return false;
        if (ArtDraw_LastCount() < kCount || c.t < 2.0) return false;
        for (const char* id : kSpecies) c.check(TextFormat("creature:%s has a model", id), art::ArtModelFor(std::string("creature:") + id) != nullptr);
        c.gt("art instances drawn", ArtDraw_LastCount(), kCount - 0.5);
        c.shot("art_quadrupeds_rest", 100.0);
        return true;
    });
    s.step("released", 10.0, [](ScenarioCtx& c) {
        Look(c);
        c.waitingFor("1.5 s of their own");
        if (c.t < 1.5) return false;
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_quadrupeds", 100.0);
        return true;
    });
}

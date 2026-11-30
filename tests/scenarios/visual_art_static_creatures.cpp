// visual/art-static-creatures (#2672 batch A): the mineral ooze, the ruin sentinel and the nest drawn by their static .glb
// (models.txt "creature:mineral_ooze", "creature:ruin_sentinel", "creature:creature_nest"), 2.2 m apart, 7 m from the camera,
// pinned in profile. The ooze's wobble and colours and the sentinel's eye stay code-driven (animals.cpp). Sandbox, day.
// Checks: each model loads, the art pass draws all three. Shot: art_static_creatures.
#include "scenario.h"
#include "animals.h"
#include "artdraw.h"
#include "artregistry.h"
#include "player.h"
#include "world.h"
#include <raymath.h>

namespace {
const char* const kSpecies[] = { "mineral_ooze", "ruin_sentinel", "creature_nest" };
constexpr int kCount = 3;
uint64_t net[kCount] = {};
Vector3 spot[kCount] = {}, side{}, away{}, up{};

Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// 7 m back from the middle one and 2 m up, aimed at it.
void Look(ScenarioCtx& c) {
    const Vector3 mid = Vector3Add(spot[1], Vector3Scale(up, 0.4f));
    c.camera(Vector3Add(Vector3Add(mid, Vector3Scale(away, -7.0f)), Vector3Scale(up, 2.0f)), mid, up);
}
bool Pin(ScenarioCtx& c) { // each at its spot, facing the same way (Animals_TestPin)
    for (int k = 0; k < kCount; ++k) {
        const int i = Animals_FindNet(net[k]);
        if (i < 0) { c.fail(TextFormat("the %s is gone", kSpecies[k])); return false; }
        Animals_TestPin(i, spot[k], side);
    }
    return true;
}
}

SCENARIO("visual/art-static-creatures") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("an ooze, a sentinel and a nest", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        player.flyMode = false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        side = Vector3CrossProduct(away, up);
        const Vector3 centre = Ground(c, feet, away, 10.0f);
        for (int k = 0; k < kCount; ++k) {
            spot[k] = Ground(c, centre, side, (k - 1) * 2.2f);
            Animals_Spawn(c.world, *c.body, kSpecies[k], spot[k], 1, false, 0.01f);
            const int i = Animals_Nearest(spot[k], 1.0f);
            if (i < 0) { c.fail(TextFormat("no %s spawned", kSpecies[k])); return true; }
            net[k] = Animals_NetId(i);
        }
        Pin(c);
        Look(c);
        return true;
    });
    s.step("their models load and draw", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the three creature models loaded and drawn (art instances " + std::to_string(ArtDraw_LastCount()) + ")");
        Look(c);
        if (!Pin(c)) return true;
        for (const char* id : kSpecies) if (!art::ArtModelFor(std::string("creature:") + id)) return false;
        if (ArtDraw_LastCount() < kCount || c.t < 1.5) return false;
        for (const char* id : kSpecies) c.check(TextFormat("creature:%s has a model", id), art::ArtModelFor(std::string("creature:") + id) != nullptr);
        c.gt("art instances drawn", ArtDraw_LastCount(), kCount - 0.5);
        c.shot("art_static_creatures", 100.0);
        return true;
    });
}

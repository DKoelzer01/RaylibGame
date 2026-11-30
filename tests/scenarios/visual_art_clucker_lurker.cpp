// visual/art-clucker-lurker (#2640): the clucker (biped) and the tunnel lurker (six legs) drawn by their .glb (models.txt
// "creature:clucker", "creature:tunnel_lurker"), side by side 2 m apart, 6 m from the camera, in profile. Sandbox, day.
// Shots: art_clucker_lurker_rest (each held at rest: the hen sits, the lurker sets its belly down with its knees up),
// then art_clucker_lurker (released for 1.5 s: standing, pecking or walking as their AI picks).
#include "scenario.h"
#include "animals.h"
#include "artdraw.h"
#include "artregistry.h"
#include "player.h"
#include "world.h"
#include <raymath.h>

namespace {
const char* const kSpecies[] = { "clucker", "tunnel_lurker" };
constexpr int kCount = 2;
uint64_t net[kCount] = {};
Vector3 spot[kCount] = {}, side{}, away{}, up{};

Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// 6 m back from the pair and 1.6 m up, aimed between them.
void Look(ScenarioCtx& c) {
    const Vector3 mid = Vector3Add(Vector3Scale(Vector3Add(spot[0], spot[1]), 0.5f), Vector3Scale(up, 0.25f));
    c.camera(Vector3Add(Vector3Add(mid, Vector3Scale(away, -6.0f)), Vector3Scale(up, 1.4f)), mid, up);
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

SCENARIO("visual/art-clucker-lurker") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("a clucker and a tunnel lurker", 30.0, [](ScenarioCtx& c) {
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
            spot[k] = Ground(c, centre, side, k == 0 ? -1.0f : 1.2f);
            Animals_Spawn(c.world, *c.body, kSpecies[k], spot[k], 1, false, 0.01f);
            const int i = Animals_Nearest(spot[k], 1.0f);
            if (i < 0) { c.fail(TextFormat("no %s spawned", kSpecies[k])); return true; }
            net[k] = Animals_NetId(i);
        }
        Pin(c);
        Look(c);
        return true;
    });
    s.step("their models load and draw, at rest", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("both creature models loaded and drawn");
        Look(c);
        if (!Pin(c)) return true; // each frame: the rest state, eased in over 0.3 s
        for (const char* id : kSpecies) if (!art::ArtModelFor(std::string("creature:") + id)) return false;
        if (ArtDraw_LastCount() < kCount || c.t < 2.0) return false;
        for (const char* id : kSpecies) c.check(TextFormat("creature:%s has a model", id), art::ArtModelFor(std::string("creature:") + id) != nullptr);
        c.gt("art instances drawn", ArtDraw_LastCount(), kCount - 0.5);
        c.shot("art_clucker_lurker_rest", 100.0);
        return true;
    });
    s.step("released", 10.0, [](ScenarioCtx& c) {
        Look(c);
        c.waitingFor("1.5 s of their own");
        if (c.t < 1.5) return false;
        c.gt("art instances drawn", ArtDraw_LastCount(), 0.5);
        c.shot("art_clucker_lurker", 100.0);
        return true;
    });
}

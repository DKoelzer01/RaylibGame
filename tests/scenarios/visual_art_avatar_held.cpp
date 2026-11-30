// visual/art-avatar-held (#2665): other players' avatars holding a bow, a sling and a throwing stone, drawn by the items'
// art models at the hand (models.txt "item:weapon_bow", "item:weapon_sling", "item:throwing_stone") instead of code boxes.
// Three standing figures 1.2 m apart, three-quarter view, 4 m from the camera. Sandbox, day.
// Shot: art_avatar_held (left to right: bow, sling, stone).
#include "scenario.h"
#include "animals.h"
#include "artdraw.h"
#include "artregistry.h"
#include "avatar.h"
#include "player.h"
#include "world.h"
#include <raymath.h>

namespace {
const char* const kHeld[] = { "weapon_bow", "weapon_sling", "throwing_stone" };
constexpr int kCount = 3;
Vector3 mid{}, away{}, up{}, side{};

Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
void Look(ScenarioCtx& c) { // 5 m back from the row, at chest height
    const Vector3 at = Vector3Add(mid, Vector3Scale(up, 1.0f));
    c.camera(Vector3Add(Vector3Add(at, Vector3Scale(away, -5.0f)), Vector3Scale(up, 0.3f)), at, up);
}
// Placed again each frame: the planet spins (as visual/art-avatar-poses).
void Place(ScenarioCtx& c) {
    auto& list = Avatar_TestAvatars();
    list.clear();
    for (int k = 0; k < kCount; ++k) {
        const Vector3 at = Ground(c, mid, side, 1.2f * k); // (from -1.2 the bow figure was cut off at the shot's left edge)
        AvatarState a;
        a.session = 2665 + k;
        a.position = c.world.renderOrigin + DVec3(c.body->toWorld(at));
        a.up = c.body->dirToWorld(Vector3Normalize(at));
        // Three-quarter view: facing the camera's left and toward it, so the right hand shows.
        a.facing = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Negate(side), Vector3Scale(away, -0.8f))));
        a.held = kHeld[k];
        list.push_back(a);
    }
}
}

SCENARIO("visual/art-avatar-held") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("three avatars holding ranged weapons", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        player.flyMode = false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        side = Vector3CrossProduct(away, up);
        mid = Ground(c, feet, away, 6.0f);
        Look(c);
        Place(c);
        return true;
    });
    s.step("the items drawn by their models", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the avatar and item models loaded and drawn, 1 s");
        Look(c);
        Place(c);
        bool loaded = art::ArtModelFor("avatar:player") != nullptr;
        for (const char* id : kHeld) loaded = loaded && art::ArtModelFor(std::string("item:") + id);
        if (!loaded || c.t < 1.0) return false;
        c.gt("art instances drawn (three avatars and three items)", ArtDraw_LastCount(), 2 * kCount - 0.5);
        c.shot("art_avatar_held", 100.0);
        return true;
    });
    s.step("cleared", 5.0, [](ScenarioCtx&) {
        Avatar_TestAvatars().clear();
        return true;
    });
}

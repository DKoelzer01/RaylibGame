// visual/art-avatar-poses (#2646): the avatar .glb (models.txt "avatar:player") standing, prone, swimming and flying,
// four figures 1.6 m apart in profile, 8 m from the camera. Prone, swim and fly were the code body before #2646; now
// each has its clip (prone, swim, fly), laid forward or leaned as DrawBody does. Sandbox, day.
// Shot: art_avatar_poses (left to right: stand, prone, swim, fly; swim moving at 1 m/s and fly at 5 m/s, in place).
#include "scenario.h"
#include "animals.h"
#include "artdraw.h"
#include "artregistry.h"
#include "avatar.h"
#include "player.h"
#include "world.h"
#include <raymath.h>

namespace {
struct Figure { const char* name; float speed, lift; };
const Figure kFigures[] = { { "stand", 0.0f, 0.0f }, { "prone", 0.0f, 0.0f }, { "swim", 1.0f, 0.3f }, { "fly", 5.0f, 0.8f } };
constexpr int kCount = 4;
Vector3 mid{}, away{}, up{}, side{};

Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// 8 m back from the row and 1.2 m up, aimed at its middle.
void Look(ScenarioCtx& c) {
    const Vector3 at = Vector3Add(mid, Vector3Scale(up, 0.6f));
    c.camera(Vector3Add(Vector3Add(at, Vector3Scale(away, -8.0f)), Vector3Scale(up, 0.6f)), at, up);
}
// The four avatars at their body-local spots, in this frame's world space: the planet spins, so (as remote players)
// they are placed again each frame. As --shot-avatar: render space plus the origin (a few mm of float is fine here).
void Place(ScenarioCtx& c) {
    auto& list = Avatar_TestAvatars();
    list.clear();
    for (int k = 0; k < kCount; ++k) {
        const Figure& fg = kFigures[k];
        Vector3 at = Ground(c, mid, side, -2.4f + 1.6f * k);
        const Vector3 u = Vector3Normalize(at);
        at = Vector3Add(at, Vector3Scale(u, fg.lift));
        AvatarState a;
        a.session = 2646 + k;
        a.position = c.world.renderOrigin + DVec3(c.body->toWorld(at));
        a.up = c.body->dirToWorld(u);
        a.facing = c.body->dirToWorld(Vector3Negate(side)); // all facing left in the shot: their profile
        a.velocity = Vector3Scale(a.facing, fg.speed);
        const std::string n = fg.name;
        if (n == "prone") a.posture = Player::Posture::Prone;
        if (n == "swim") { a.swimming = true; a.grounded = false; }
        if (n == "fly") { a.flying = true; a.grounded = false; a.jetpack = true; }
        if (n == "stand") a.held = "stone_pickaxe";
        list.push_back(a);
    }
}
}

SCENARIO("visual/art-avatar-poses") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("four posed avatars", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        player.flyMode = false;
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        up = Vector3Normalize(feet);
        away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        side = Vector3CrossProduct(away, up);
        mid = Ground(c, feet, away, 10.0f);
        Look(c);
        Place(c);
        return true;
    });
    s.step("all four drawn by the .glb", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("the avatar model loaded and drawn, 2 s of motion");
        Look(c);
        Place(c);
        if (!art::ArtModelFor("avatar:player") || c.t < 2.0) return false;
        c.check("avatar:player has a model", art::ArtModelFor("avatar:player") != nullptr);
        c.gt("art instances drawn (the four avatars at least)", ArtDraw_LastCount(), kCount - 0.5);
        c.shot("art_avatar_poses", 100.0);
        return true;
    });
    s.step("cleared", 5.0, [](ScenarioCtx&) {
        Avatar_TestAvatars().clear();
        return true;
    });
}

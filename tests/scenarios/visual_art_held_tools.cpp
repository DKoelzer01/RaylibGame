// visual/art-held-tools (#2672 batch G): the axe, the shovel and the hoe drawn by their .glb models (models.txt "item:axe",
// "item:shovel", "item:hoe"; one model a tool type, its "head" tinted) in place of their code boxes: in first person (a
// composed iron one each, selected on the hotbar as a player would: keys 4, 5, 6), and in third person (four avatars 1.2 m
// apart in profile holding a stone pickaxe, an iron axe, a steel shovel and a titanium hoe, at the hand as remote players).
// Sandbox, day. Shots: art_held_axe, art_held_shovel, art_held_hoe, art_held_tools_avatars.
#include "scenario.h"
#include "animals.h"
#include "artdraw.h"
#include "artmodel.h"
#include "artregistry.h"
#include "avatar.h"
#include "composed.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
const char* const kModels[] = { "item:pickaxe", "item:axe", "item:shovel", "item:hoe" };
const char* const kTools[] = { "tool_axe", "tool_shovel", "tool_hoe" };
const char* const kHeld[] = { "stone_pickaxe", "iron_axe", "steel_shovel", "titanium_hoe" };
Vector3 mid{}, away{}, up{}, side{};

Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) { // d metres from `near` along the ground
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// 6 m back from the row (4.8 m wide), aimed at the hands' height.
void Look(ScenarioCtx& c) {
    const Vector3 at = Vector3Add(mid, Vector3Scale(up, 1.1f));
    c.camera(Vector3Add(Vector3Add(at, Vector3Scale(away, -6.0f)), Vector3Scale(up, 0.3f)), at, up);
}
// The avatars at their body-local spots in this frame's world space (the planet spins: placed again each frame).
void Place(ScenarioCtx& c) {
    auto& list = Avatar_TestAvatars();
    list.clear();
    for (int k = 0; k < 4; ++k) {
        const Vector3 at = Ground(c, mid, side, -1.8f + 1.2f * k);
        AvatarState a;
        a.session = 2672 + k;
        a.position = c.world.renderOrigin + DVec3(c.body->toWorld(at));
        a.up = c.body->dirToWorld(Vector3Normalize(at));
        a.facing = c.body->dirToWorld(Vector3Negate(side)); // facing left in the shot: the tool in the near (right) hand
        a.held = kHeld[k];
        list.push_back(a);
    }
}
}

SCENARIO("visual/art-held-tools") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("stand; the tool models load", 30.0, [](ScenarioCtx& c) {
        if (c.t < 0.05) { player.flyMode = false; player.spawnOn(c.world, *c.body, c.spawnDirWorld()); terrainTool.creative = false; }
        for (const char* id : kModels)
            if (!art::ArtModelFor(id)) { c.waitingFor(std::string(id) + " to load"); return false; }
        c.waitingFor("an idle world");
        if (c.t < 1.0 || !WorldIdle()) return false;
        for (const char* id : kModels)
            c.check(std::string(id) + " has a head material", art::ArtModelFor(id)->materialIndex("head") >= 0);
        for (int k = 0; k < 3; ++k) {
            inventory.addInstance(kTools[k], Composed_MakeData("iron"));
            Hotbar_Bind(3 + k, kTools[k]);
        }
        gScenarioInput = true;
        return true;
    });
    for (int k = 0; k < 3; ++k) {
        s.step(std::string("the iron ") + (kTools[k] + 5) + " in hand", 5.0, [k](ScenarioCtx& c) {
            player.flyMode = false;
            gFakeSlot = 3 + k;
            if (c.t < 1.5) return false; // selected and raised
            c.check(std::string(kTools[k]) + " in hand", terrainTool.heldTool == kTools[k], "held '" + terrainTool.heldTool + "'");
            c.shot(std::string("art_held_") + (kTools[k] + 5), 100.0);
            return true;
        });
    }
    s.step("four avatars holding a tool each", 20.0, [](ScenarioCtx& c) {
        gScenarioInput = false;
        if (c.t < 0.05) {
            Animals_SetNaturalSpawns(false);
            const Vector3 feet = c.body->toLocalD(player.position).toFloat();
            up = Vector3Normalize(feet);
            away = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
            side = Vector3CrossProduct(away, up);
            mid = Ground(c, feet, away, 6.0f);
        }
        Look(c);
        Place(c);
        c.waitingFor("2 s of the avatars (art instances " + std::to_string(ArtDraw_LastCount()) + ")");
        if (c.t < 2.0) return false;
        c.gt("art instances drawn (four avatars and four tools)", ArtDraw_LastCount(), 7.5);
        c.shot("art_held_tools_avatars", 100.0);
        return true;
    });
    s.step("cleared", 5.0, [](ScenarioCtx&) {
        Avatar_TestAvatars().clear();
        return true;
    });
}

// visual/art-ranged (#2620): the bow, the sling and the throwing stone in the hand by their art models (models.txt
// "item:weapon_bow", "item:weapon_sling", "item:throwing_stone"), and an arrow in flight by "proj:arrow". Through the real
// input path (RMB held draws the bow and winds the sling, an LMB tap shoots), in the sandbox, looking level ahead.
// Shots: art_ranged_bow_rest, art_ranged_bow_drawn (the string at the cheek, an arrow on it), art_ranged_arrow (just
// after the release, the arrow leaving), art_ranged_sling (wound up), art_ranged_stone.
#include "scenario.h"
#include "artregistry.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "projectiles.h"
#include "ranged.h"
#include "world.h"
#include <raymath.h>

namespace {
constexpr uint64_t kLmb = 1ull << (int)Act::Primary, kRmb = 1ull << (int)Act::Secondary;

void Give(int slot, const char* id, int count) {
    InvSlot& s = inventory.grid()[Inventory::kGrid + slot];
    s = InvSlot{}; s.id = id; s.centi = 100 * count;
}
// Level ahead, a little up (the arrow's flight against the sky and the far ground).
void LookAhead(ScenarioCtx& c) {
    const Vector3 up = Vector3Normalize(c.body->toLocal(c.world.camera.position));
    const Vector3 f = c.body->dirToLocal(player.forward);
    const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Add(flat, Vector3Scale(up, 0.08f))));
}
bool Holding(ScenarioCtx& c, int slot, const char* what) {
    if (Hotbar_Selected() == slot) return true;
    c.waitingFor(std::string("the ") + what + " in hand");
    return false;
}
}

SCENARIO("visual/art-ranged") {
    s.tags = { "visual", "art" }; // (#2663) not "combat": the runner's headless batch runs tag:combat, and art models need GL
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a bow, a sling, throwing stones and arrows", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false; // the hands show only on foot
        for (const char* id : { "arrow_flint", "arrow_bronze", "arrow_iron", "throwing_stone", "stone", "gravel" }) inventory.removeAmount(id, inventory.count(id));
        Give(0, "weapon_bow", 1);
        Give(1, "weapon_sling", 1);
        Give(2, "throwing_stone", 4);
        Give(3, "arrow_flint", 5);
        gScenarioInput = true;
        gFakeSlot = 0;
        return true;
    });
    s.step("the bow at rest", 10.0, [](ScenarioCtx& c) {
        LookAhead(c);
        if (!Holding(c, 0, "bow")) return false;
        c.waitingFor("the models loaded, 0.5 s held");
        if (!art::ArtModelFor("item:weapon_bow") || !art::ArtModelFor("proj:arrow") || c.t < 0.5) return false;
        c.shot("art_ranged_bow_rest", 100.0);
        return true;
    });
    s.step("the bow drawn full", 5.0, [](ScenarioCtx& c) {
        LookAhead(c);
        gFakeHeld |= kRmb;
        c.waitingFor("a full draw (0.8 s)");
        if (Ranged_Draw() < 0.99f || c.t < 1.0) return false;
        c.gt("drawn", Ranged_Draw(), 0.95);
        c.shot("art_ranged_bow_drawn", 100.0);
        return true;
    });
    s.step("the arrow leaves", 5.0, [](ScenarioCtx& c) {
        static long pressed = -1;
        static int throws0 = 0;
        if (pressed < 0) { throws0 = Ranged_Throws(); gFakeHeld |= kLmb; pressed = c.frame; return false; }
        if (c.frame > pressed) gFakeHeld &= ~kLmb;
        c.waitingFor("the shot out and the arrow model drawing it, 2 m off");
        if (Ranged_Throws() == throws0 || Projectiles_ArtDrawn() < 1) return false;
        gFakeHeld = 0;
        c.eq("one arrow shot", Ranged_Throws() - throws0, 1);
        c.gt("arrows drawn by the model", Projectiles_ArtDrawn(), 0.5);
        c.shot("art_ranged_arrow", 100.0);
        return true;
    });
    s.step("the sling wound up", 8.0, [](ScenarioCtx& c) {
        LookAhead(c);
        static int stage = 0;
        if (stage == 0) { if (c.t < 0.8) return false; gFakeSlot = 1; stage = 1; return false; } // (the cooldown)
        if (!Holding(c, 1, "sling")) return false;
        gFakeHeld |= kRmb;
        c.waitingFor("1 s wound up");
        if (!art::ArtModelFor("item:weapon_sling") || !Ranged_Aiming() || c.t < 2.0) return false;
        c.shot("art_ranged_sling", 100.0);
        gFakeHeld = 0;
        return true;
    });
    s.step("a throwing stone", 5.0, [](ScenarioCtx& c) {
        LookAhead(c);
        gFakeSlot = 2;
        if (!Holding(c, 2, "throwing stone")) return false;
        c.waitingFor("0.5 s held");
        if (!art::ArtModelFor("item:throwing_stone") || c.t < 0.5) return false;
        c.shot("art_ranged_stone", 100.0);
        gScenarioInput = false;
        return true;
    });
}

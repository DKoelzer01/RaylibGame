// combat/throw (#1221, Combat 7 PR 2): the player's thrown weapons, through the real input path (RMB held aims, an LMB tap
// throws) in the sandbox, at a training dummy (a hornhide pinned side-on, 8 m ahead).
//   stone: a throwing stone (15 m/s, blunt) aimed up for its drop hits the dummy; the stack is one fewer.
//   spear: the spear (20 m/s, pierce) hits it too; it leaves the hand and lands as a pile by the dummy (it never breaks);
//          walking to the pile takes it back.
// combat/projectile-wall: a stone-brick wall 4 m ahead, the dummy behind it at 8 m: the stone stops at the wall (a Part
// event, never a creature hit) and lands in front of it.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "creatures.h"   // Throw_Aim
#include "fluid.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "projectiles.h"
#include "ranged.h"
#include "survival.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <memory>

namespace {
constexpr uint64_t kLmb = 1ull << (int)Act::Primary, kRmb = 1ull << (int)Act::Secondary;
struct St {
    uint64_t net = 0; Vector3 at{}, face{};
    float hp0 = 0.0f; int throws0 = 0, hits0 = 0, piles0 = 0, parts0 = 0;
    long pressFrame = -1;
} S;

void Stand(ScenarioCtx& c) { player.flyMode = false; player.spawnOn(c.world, *c.body, c.spawnDirWorld()); }
Vector3 EyeLocal(ScenarioCtx& c) { return c.body->toLocal(c.world.camera.position); }

// The ground point d m straight ahead of the eye, and the view's flat ahead and right (body-local).
Vector3 GroundAhead(ScenarioCtx& c, float d, Vector3& flat, Vector3& right) {
    const Vector3 eye = EyeLocal(c), up = Vector3Normalize(eye);
    const Vector3 f = c.body->dirToLocal(player.forward);
    flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
    right = Vector3Normalize(Vector3CrossProduct(flat, up));
    const Vector3 dir = Vector3Normalize(Vector3Add(eye, Vector3Scale(flat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}

int Idx() { return S.net ? Animals_FindNet(S.net) : -1; }
void Pin() { if (Idx() >= 0) Animals_TestPin(Idx(), S.at, S.face); }
Vector3 DummyCentre() { return Vector3Add(S.at, Vector3Scale(Vector3Normalize(S.at), 0.6f)); } // half a hornhide's 1.2 m

// Look along the arc that lands a `kind` shot on the dummy's middle (the view is the throw's direction).
void AimAtDummy(ScenarioCtx& c, const char* kind, float speed = 0.0f) { // speed 0: the kind's (a drawn bow passes its own)
    ProjKind k;
    if (!Proj_KindNamed(kind, k)) return;
    const Vector3 eye = EyeLocal(c);
    Vector3 vel;
    Throw_Aim(eye, DummyCentre(), Vector3Normalize(eye), speed > 0.0f ? speed : Proj_Kind(k).speed, 9.81f * Fluid::GravityScale(*c.body), vel);
    player.forward = c.body->dirToWorld(Vector3Normalize(vel));
}

void Give(int slot, const char* id, int count) {
    InvSlot& s = inventory.grid()[Inventory::kGrid + slot];
    s = InvSlot{}; s.id = id; s.centi = 100 * count;
}

void Track() { S.hp0 = Animals_HealthOf(Idx()); S.throws0 = Ranged_Throws(); S.hits0 = Ranged_Hits(); S.piles0 = Combat_DroppedPiles(); S.parts0 = Projectiles_Events(ProjEvent::Part); S.pressFrame = -1; }

// Hold RMB `hold` s (the aim; a bow's draw), then tap LMB for a frame; true once the throw is out.
bool AimAndThrow(ScenarioCtx& c, double from, double hold = 0.4) {
    gFakeHeld |= kRmb;
    if (c.t < from + hold) return false;
    if (S.pressFrame < 0) { gFakeHeld |= kLmb; S.pressFrame = c.frame; c.cue(); return false; }
    if (c.frame > S.pressFrame) gFakeHeld &= ~kLmb;
    return Ranged_Throws() > S.throws0;
}

void DummyAhead(ScenarioCtx& c, float d) {
    Vector3 flat, right;
    S.at = GroundAhead(c, d, flat, right);
    S.face = right; // side-on
    const int before = Animals_Count();
    Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
    if (!c.check("a hornhide for the dummy", Animals_Count() > before)) { c.fail("no dummy"); return; }
    S.net = Animals_NetId(Animals_Count() - 1);
    Pin();
}

void Settle(ScenarioDef& s) {
    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Stand(c);
        return true;
    });
}
}

SCENARIO("combat/throw") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    s.args = { "--day" };
    Settle(s);
    s.step("a dummy 8 m ahead, stones and a spear on the hotbar", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false; // standing
        if (!c.check("the throws are on (RAYLIBGAME_COMBAT7)", Combat7_On())) { c.fail("RAYLIBGAME_COMBAT7=0"); return true; }
        Give(0, "throwing_stone", 5);
        Give(1, "weapon_spear", 1);
        DummyAhead(c, 8.0f);
        gScenarioInput = true;
        gFakeSlot = 0;
        return true;
    });
    s.step("stone: RMB aims, LMB throws, it hits", 6.0, [](ScenarioCtx& c) {
        Pin();
        if (Hotbar_Selected() != 0) { c.waitingFor("the stones in hand"); return false; }
        static double from = -1.0;
        if (from < 0.0) { from = c.t; Track(); }
        if (S.pressFrame < 0) AimAtDummy(c, "thrown_stone");
        if (!AimAndThrow(c, from)) { c.waitingFor("the throw"); return false; }
        c.check("aiming while RMB is held", Ranged_Aiming());
        if (Ranged_Hits() == S.hits0 && Projectiles_Count() > 0) { c.waitingFor("the stone to land"); return false; }
        gFakeHeld = 0;
        c.eq("one throw", Ranged_Throws() - S.throws0, 1);
        c.eq("it hit the dummy", Ranged_Hits() - S.hits0, 1);
        c.check("the dummy is hurt", Animals_HealthOf(Idx()) < S.hp0, "health " + std::to_string(S.hp0) + " -> " + std::to_string(Animals_HealthOf(Idx())));
        c.eq("a stone left the hand", inventory.count("throwing_stone"), 4);
        return true;
    });
    s.step("spear: thrown, hits, lands as a pile", 6.0, [](ScenarioCtx& c) {
        Pin();
        static int stage = 0;
        static double from = 0.0;
        if (stage == 0) { if (c.t < 0.7) return false; gFakeSlot = 1; stage = 1; return false; } // (the throw's cooldown)
        if (stage == 1) { if (Hotbar_Selected() != 1) { c.waitingFor("the spear in hand"); return false; } from = c.t; Track(); stage = 2; }
        if (S.pressFrame < 0) AimAtDummy(c, "thrown_spear");
        if (!AimAndThrow(c, from)) { c.waitingFor("the throw"); return false; }
        if (Projectiles_Count() > 0) { c.waitingFor("the spear to land"); return false; }
        gFakeHeld = 0;
        c.eq("it hit the dummy", Ranged_Hits() - S.hits0, 1);
        c.check("the dummy is hurt", Animals_HealthOf(Idx()) < S.hp0);
        c.eq("the spear left the hand", inventory.held("weapon_spear"), 0);
        c.eq("it lies as a pile", Combat_DroppedPiles() - S.piles0, 1);
        return true;
    });
    s.step("walk to the pile: the spear comes back", 6.0, [](ScenarioCtx& c) {
        Pin();
        static bool moved = false;
        Vector3 pile;
        if (!moved) {
            if (!c.check("a pile near the dummy", Combat_PileNear(c.body->name, S.at, 3.0f, pile))) { c.fail("no pile"); return true; }
            if (c.t < 0.3) return false; // (away from it first: a dropped pile waits for its dropper to have left)
            player.position = c.body->toWorldD(DVec3(Vector3Add(pile, Vector3Scale(Vector3Normalize(pile), 0.3f))));
            player.velocity = c.body->surfaceVelocity(player.position.toFloat());
            moved = true;
            return false;
        }
        if (inventory.held("weapon_spear") < 1) { c.waitingFor("the pickup"); return false; }
        c.eq("the spear is back", inventory.held("weapon_spear"), 1);
        gScenarioInput = false;
        return true;
    });
}

SCENARIO("combat/projectile-wall") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.args = { "--day" };
    Settle(s);
    s.step("a wall 4 m ahead, the dummy behind it at 8 m", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        Give(0, "throwing_stone", 3);
        DummyAhead(c, 8.0f);
        // A stone-brick wall 2 cells thick, 4 m wide and 3 m high, its middle 4 m ahead, across the line to the dummy.
        Vector3 flat, right;
        const Vector3 mid = GroundAhead(c, 4.0f, flat, right);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(mid, 0.0f, true);
        const int mat = std::max(0, BuildMaterialForItem("stone_brick"));
        int built = 0;
        for (float w = -2.0f; w <= 2.0f; w += 0.25f)
            for (float h = -0.5f; h <= 3.0f; h += 0.25f)
                for (float t = 0.0f; t <= 0.5f; t += 0.25f) {
                    const Vector3 p = Vector3Add(Vector3Add(Vector3Add(mid, Vector3Scale(right, w)), Vector3Scale(Vector3Normalize(mid), h)), Vector3Scale(flat, t));
                    const Int3 cell = plot->cellAt(plot->toPlot(p));
                    if (plot->partAt(cell) < 0) built += plot->place(Part{ PartType::Cube, cell, 0, (uint8_t)mat }) >= 0;
                }
        c.check("the wall is built", built > 40, std::to_string(built) + " cubes");
        gScenarioInput = true;
        gFakeSlot = 0;
        return true;
    });
    s.step("the stone stops at the wall", 6.0, [](ScenarioCtx& c) {
        Pin();
        if (Hotbar_Selected() != 0) { c.waitingFor("the stones in hand"); return false; }
        static double from = -1.0;
        if (from < 0.0) { from = c.t; Track(); }
        if (S.pressFrame < 0) AimAtDummy(c, "thrown_stone");
        if (!AimAndThrow(c, from)) { c.waitingFor("the throw"); return false; }
        if (Projectiles_Count() > 0) { c.waitingFor("the stone to stop"); return false; }
        gFakeHeld = 0;
        c.eq("it stopped at a part", Projectiles_Events(ProjEvent::Part) - S.parts0, 1);
        c.eq("never reached the dummy", Ranged_Hits() - S.hits0, 0);
        c.near("the dummy is unhurt", Animals_HealthOf(Idx()), S.hp0, 1e-3);
        Vector3 pile;
        const Vector3 eye = EyeLocal(c);
        if (Combat_PileNear(c.body->name, eye, 6.0f, pile)) c.lt("it lies in front of the wall (m from the eye)", Vector3Distance(pile, eye), 4.6);
        else c.note("the stone broke at the wall (no pile)");
        gScenarioInput = false;
        return true;
    });
}

// combat/bow-arc (#1221 PR 2b): a bow drawn full (0.8 s: 60 m/s, the view narrowed) hits a dummy 20 m off and uses one
// arrow; a sling slings gravel at it (30 m/s) and hits too.
SCENARIO("combat/bow-arc") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.args = { "--day" };
    Settle(s);
    s.step("a dummy 20 m ahead; a bow, a sling, arrows and gravel", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        for (const char* id : { "arrow_flint", "arrow_bronze", "arrow_iron", "throwing_stone", "stone", "gravel" }) inventory.removeAmount(id, inventory.count(id));
        Give(0, "weapon_bow", 1);
        Give(1, "weapon_sling", 1);
        Give(2, "arrow_flint", 3);
        Give(3, "gravel", 5);
        DummyAhead(c, 20.0f);
        gScenarioInput = true;
        gFakeSlot = 0;
        return true;
    });
    s.step("the bow: a full draw narrows the view, the arrow hits", 6.0, [](ScenarioCtx& c) {
        Pin();
        if (Hotbar_Selected() != 0) { c.waitingFor("the bow in hand"); return false; }
        static double from = -1.0;
        static float drawMax = 0.0f, fovMin = 1.0f;
        if (from < 0.0) { from = c.t; Track(); }
        if (S.pressFrame < 0) { AimAtDummy(c, "arrow_flint", 60.0f); drawMax = std::max(drawMax, Ranged_Draw()); fovMin = std::min(fovMin, Ranged_FovScale()); }
        if (!AimAndThrow(c, from, 1.0)) { c.waitingFor("the shot"); return false; }
        if (Ranged_Hits() == S.hits0 && Projectiles_Count() > 0) { c.waitingFor("the arrow to land"); return false; }
        gFakeHeld = 0;
        c.near("drawn full", drawMax, 1.0, 1e-3);
        c.lt("the view narrowed (x)", fovMin, 0.8);
        c.eq("it hit the dummy", Ranged_Hits() - S.hits0, 1);
        c.check("the dummy is hurt", Animals_HealthOf(Idx()) < S.hp0);
        c.eq("one arrow used", inventory.count("arrow_flint"), 2);
        return true;
    });
    s.step("the sling: gravel at 30 m/s hits too", 6.0, [](ScenarioCtx& c) {
        Pin();
        static int stage = 0;
        static double from = 0.0;
        if (stage == 0) { if (c.t < 0.7) return false; gFakeSlot = 1; stage = 1; return false; } // (the cooldown)
        if (stage == 1) { if (Hotbar_Selected() != 1) { c.waitingFor("the sling in hand"); return false; } from = c.t; Track(); stage = 2; }
        if (S.pressFrame < 0) AimAtDummy(c, "sling_stone");
        if (!AimAndThrow(c, from)) { c.waitingFor("the shot"); return false; }
        if (Ranged_Hits() == S.hits0 && Projectiles_Count() > 0) { c.waitingFor("the stone to land"); return false; }
        gFakeHeld = 0;
        c.eq("it hit the dummy", Ranged_Hits() - S.hits0, 1);
        c.eq("one gravel used", inventory.count("gravel"), 4);
        gScenarioInput = false;
        return true;
    });
}

// combat/arrow-recover (#1221 PR 2b): arrows shot into the ground 8 m ahead land as piles (an iron arrow breaks 10 %);
// walking onto one takes the arrow back.
SCENARIO("combat/arrow-recover") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.args = { "--day" };
    Settle(s);
    s.step("a bow and 5 iron arrows", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        for (const char* id : { "arrow_flint", "arrow_bronze", "arrow_iron" }) inventory.removeAmount(id, inventory.count(id));
        Give(0, "weapon_bow", 1);
        Give(2, "arrow_iron", 5);
        Vector3 flat, right;
        S.at = GroundAhead(c, 8.0f, flat, right);
        gScenarioInput = true;
        gFakeSlot = 0;
        return true;
    });
    s.step("shoot into the ground until one lands as a pile", 15.0, [](ScenarioCtx& c) {
        if (Hotbar_Selected() != 0) { c.waitingFor("the bow in hand"); return false; }
        static double from = -1.0;
        static int shots = 0;
        static int piles0 = -1;
        if (piles0 < 0) piles0 = Combat_DroppedPiles();
        if (Combat_DroppedPiles() > piles0 && Projectiles_Count() == 0) {
            gFakeHeld = 0;
            c.metric("shots until a pile", shots, "", false);
            c.eq("arrows left", inventory.count("arrow_iron"), 5 - shots);
            return true;
        }
        if (shots >= 5) { c.fail("5 arrows, no pile (all broke?)"); return true; }
        if (from < 0.0) {
            if (Projectiles_Count() > 0 || c.t < 0.7 * shots) { gFakeHeld = 0; return false; } // (the last one in flight; the cooldown)
            from = c.t; Track();
        }
        player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(S.at, EyeLocal(c))));
        if (!AimAndThrow(c, from, 0.3)) { c.waitingFor("the shot"); return false; }
        gFakeHeld = 0; ++shots; from = -1.0;
        return false;
    });
    s.step("walk onto the pile: the arrow comes back", 6.0, [](ScenarioCtx& c) {
        static bool moved = false;
        static int before = 0;
        Vector3 pile;
        if (!moved) {
            if (!c.check("a pile near the aim point", Combat_PileNear(c.body->name, S.at, 4.0f, pile))) { c.fail("no pile"); return true; }
            if (c.t < 0.3) return false;
            before = inventory.count("arrow_iron");
            player.position = c.body->toWorldD(DVec3(Vector3Add(pile, Vector3Scale(Vector3Normalize(pile), 0.3f))));
            player.velocity = c.body->surfaceVelocity(player.position.toFloat());
            moved = true;
            return false;
        }
        if (inventory.count("arrow_iron") <= before) { c.waitingFor("the pickup"); return false; }
        c.eq("the arrow is back", inventory.count("arrow_iron"), before + 1);
        gScenarioInput = false;
        return true;
    });
}

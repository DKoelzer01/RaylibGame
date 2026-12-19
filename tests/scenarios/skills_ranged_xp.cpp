// skills/ranged-xp (#3359): a ranged hit pays only the skill the launcher trains, through the real input path (RMB held
// aims, an LMB tap shoots) at a hornhide pinned side-on 20 m ahead.
//   bow:   a full draw (1.0 s, 60 m/s) pays Bows by the share of the dummy's health the hit took (#3477); Thrown, Polearms
//          and every other skill stay flat.
//   spear: the same dummy, a thrown spear pays Thrown; Bows and Polearms stay flat (a thrown spear is Thrown, not
//          Polearms).
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "creaturetier.h" // Creature_Tier: the XP scale reads the species' tier, not its health band
#include "creatures.h"   // Throw_Aim
#include "fluid.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "playersession.h"
#include "projectiles.h"
#include "ranged.h"
#include "skillplay.h"
#include "skills.h"
#include "survival.h"
#include "world.h"
#include <raymath.h>
#include <algorithm> // std::min: the hit's damage share, capped at 1
#include <cmath>
#include <map>
#include <memory>
#include <string>

namespace {
constexpr uint64_t kLmb = 1ull << (int)Act::Primary, kRmb = 1ull << (int)Act::Secondary;
struct St {
    uint64_t net = 0; Vector3 at{}, face{};
    float hp0 = 0.0f, shotDamage = 0.0f; int throws0 = 0, hits0 = 0, piles0 = 0, parts0 = 0;
    long pressFrame = -1;
} S;

double Xp(const char* id) { auto it = LocalSession().skills.xp.find(id); return it == LocalSession().skills.xp.end() ? 0.0 : it->second; }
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
    S.shotDamage = 9.0f; // the shot's damage (arrow_flint's row in projectiles.txt): the scenario flies only that arrow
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

// Every skill's XP now, by id (Skills_All).
std::map<std::string, double> XpAll() {
    std::map<std::string, double> out;
    for (const SkillDef& d : Skills_All()) out[d.id] = Xp(d.id.c_str());
    return out;
}
}
SCENARIO("skills/ranged-xp") {
    s.tags = { "skills", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    s.args = { "--day" };
    Settle(s);
    s.step("a dummy 20 m ahead, a bow, arrows, a spear", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false; // standing
        for (const char* id : { "arrow_flint", "arrow_bronze", "arrow_iron" }) inventory.removeAmount(id, inventory.count(id));
        Give(0, "weapon_bow", 1);
        Give(1, "weapon_spear", 1);
        Give(2, "arrow_flint", 3);
        DummyAhead(c, 20.0f);
        gScenarioInput = true;
        gFakeSlot = 0;
        return true;
    });
    s.step("a bow hit pays Bows only", 8.0, [](ScenarioCtx& c) {
        Pin();
        if (Hotbar_Selected() != 0) { c.waitingFor("the bow in hand"); return false; }
        static double from = -1.0;
        static std::map<std::string, double> before;
        if (from < 0.0) { from = c.t; Track(); before = XpAll(); }
        if (S.pressFrame < 0) AimAtDummy(c, "arrow_flint", 60.0f);
        if (!AimAndThrow(c, from, 1.0)) { c.waitingFor("the shot"); return false; }
        if (Ranged_Hits() == S.hits0 && Projectiles_Count() > 0) { c.waitingFor("the arrow to land"); return false; }
        gFakeHeld = 0;
        c.eq("one hit", Ranged_Hits() - S.hits0, 1);
        const float dealt = Idx() >= 0 ? S.hp0 - Animals_HealthOf(Idx()) : S.hp0; // the health the hit took (a fallen dummy: all of it)
        c.gt("Bows XP rose", Xp("bows"), before["bows"]);
        if (dealt < 40.0f) // the dummy still stands: the hit pays by its damage share only (a kill adds the rest of the fight)
            c.near("Bows XP: 4 x scale x kFightHits x kHitShare x (damage dealt / max health 40)", Xp("bows") - before["bows"], 4.0 * Skills_CombatXpScale(Creature_Tier("hornhide", 40.0f), Skills_WeaponTier(S.shotDamage)) * kFightHits * kHitShare * std::min(1.0, dealt / 40.0) * (double)worldXpRate, 0.15);
        for (const auto& [id, xp0] : before)
            if (id != "bows") c.eq("no " + id + " XP", Xp(id.c_str()), xp0);
        return true;
    });
    s.step("a thrown spear pays Thrown only", 8.0, [](ScenarioCtx& c) {
        Pin();
        static int stage = 0;
        static double from = 0.0;
        static std::map<std::string, double> before;
        if (stage == 0) { if (c.t < 0.7) return false; gFakeSlot = 1; stage = 1; before = XpAll(); return false; } // (the throw's cooldown)
        if (stage == 1) { if (Hotbar_Selected() != 1) { c.waitingFor("the spear in hand"); return false; } from = c.t; Track(); stage = 2; }
        if (S.pressFrame < 0) AimAtDummy(c, "thrown_spear");
        if (!AimAndThrow(c, from)) { c.waitingFor("the throw"); return false; }
        if (Projectiles_Count() > 0) { c.waitingFor("the spear to land"); return false; }
        gFakeHeld = 0;
        c.eq("one hit", Ranged_Hits() - S.hits0, 1);
        c.gt("Thrown XP rose", Xp("thrown"), before["thrown"]);
        for (const auto& [id, xp0] : before)
            if (id != "thrown") c.eq("no " + id + " XP", Xp(id.c_str()), xp0);
        gScenarioInput = false;
        return true;
    });
}

// skills/combat-xp (#3358): the melee and defence skills earn XP from fighting, through the game's own code.
//   hit:     a bronze sword (9 damage, tier 3) light hit on a hornhide (health 40) pays Blades 4 x 1.8 x 5 x 0.6 x (9/40) (a hit pays by the share of the creature's health it takes, #3477).
//   perk:    Keen Edge 10 makes the same hit x1.2 (the stat hook in MeleeFrame).
//   armour:  a hit taken bare pays nothing; in bronze it pays Armour by the worn set's load class (4 / 5 / 6) x 1.8 (a 10 damage hit is tier 2).
//   shield:  a block pays Shields 3 x 1.8, a parry 6 x 1.8.
#include "scenario.h"
#include "animals.h"
#include "armour.h"
#include "combat.h"
#include "composed.h"
#include "creaturetier.h"
#include "damage.h"
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "itemdata.h"
#include "melee.h"
#include "player.h"
#include "playerinput.h"
#include "playersession.h"
#include "simclock.h"
#include "skillplay.h"
#include "skills.h"
#include "survival.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

namespace {
struct St {
    uint64_t net = 0; Vector3 at{}, face{};
    int cell = -1, hits0 = 0, swings0 = 0;
    float hp0 = 0.0f, hpAtHit = -1.0f;
    double xp0 = 0.0;
    long pressFrame = -1;
} S;

constexpr uint64_t kLmb = 1ull << (int)Act::Primary;

double Xp(const char* id) { auto it = LocalSession().skills.xp.find(id); return it == LocalSession().skills.xp.end() ? 0.0 : it->second; }
void Stand(ScenarioCtx& c) { player.flyMode = false; player.spawnOn(c.world, *c.body, c.spawnDirWorld()); }
Vector3 EyeLocal(ScenarioCtx& c) { return c.body->toLocal(c.world.camera.position); }
Vector3 GroundAhead(ScenarioCtx& c, float d, Vector3& right) {
    const Vector3 eye = EyeLocal(c), up = Vector3Normalize(eye);
    const Vector3 f = c.body->dirToLocal(player.forward);
    const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
    right = Vector3Normalize(Vector3CrossProduct(flat, up));
    const Vector3 dir = Vector3Normalize(Vector3Add(eye, Vector3Scale(flat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
int Idx() { return S.net ? Animals_FindNet(S.net) : -1; }
void Pin() { if (Idx() >= 0) Animals_TestPin(Idx(), S.at, S.face); }
void LookAtDummy(ScenarioCtx& c) {
    const Vector3 centre = Vector3Add(S.at, Vector3Scale(Vector3Normalize(S.at), 0.6f));
    const Vector3 to = Vector3Subtract(c.body->toWorld(centre), c.world.camera.position);
    if (Vector3Length(to) > 0.1f) player.forward = Vector3Normalize(to);
}
int SwordCell() { for (int i = 0; i < Inventory::kCells; ++i) if (inventory.grid()[i].id == "weapon_sword" && inventory.grid()[i].hasData()) return i; return -1; }

// A fresh hit on the local player: no stagger or poise carry-over.
DamageResult Hit(const DamageEvent& e) {
    survival.health = 100.0f;
    survival.poise.value = survival.poise.max;
    survival.poise.stagger = 0.0f;
    survival.poise.immune = 0.0f;
    survival.hyperArmour = false;
    return Combat_Damage(LocalSession(), e);
}
DamageEvent Blow(float amount) { DamageEvent e; e.amount = amount; e.type = DamageType::Blunt; e.kind = DamageKind::Melee; return e; }

// One light swing at the dummy: press once, wait for the swing to end; returns true when done.
bool Swing(ScenarioCtx& c) {
    Pin(); LookAtDummy(c);
    if (c.t < 0.3) return false;
    const MeleeState& m = Animals_Melee();
    if (S.pressFrame < 0) {
        S.hp0 = Animals_HealthOf(Idx()); S.hits0 = Animals_MeleeHits(); S.swings0 = m.swings; S.hpAtHit = -1.0f;
        S.xp0 = Xp("blades");
        gFakeHeld |= kLmb; S.pressFrame = c.frame; c.cue();
        return false;
    }
    if (c.frame > S.pressFrame) gFakeHeld &= ~kLmb;
    if (S.hpAtHit < 0 && Animals_MeleeHits() > S.hits0) S.hpAtHit = Animals_HealthOf(Idx());
    if (m.swings == S.swings0 || m.phase != MeleePhase::Idle || c.t < 1.5) { c.waitingFor("the swing to finish"); return false; }
    return true;
}
}

SCENARIO("skills/combat-xp") {
    s.tags = { "skills", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 120.0;
    s.args = { "--day" };

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Stand(c);
        return true;
    });
    s.step("a bronze sword and a dummy", 6.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        const Recipe* sword = nullptr;
        for (const Recipe& r : itemDB.recipes()) if (r.output == "weapon_sword" && !r.inputs.empty() && r.inputs[0].first == "bronze_blade") sword = &r;
        if (!c.check("a bronze sword recipe", sword != nullptr)) { c.fail("no recipe"); return true; }
        for (const auto& in : sword->inputs) inventory.add(ItemMatches(in.first, "oak_planks") ? "oak_planks" : in.first, in.second);
        c.check("crafted", inventory.craft(*sword));
        Vector3 right;
        S.at = GroundAhead(c, 1.3f, right);
        S.face = Vector3CrossProduct(Vector3Normalize(EyeLocal(c)), right); // its back to the player
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
        if (!c.check("a hornhide for the dummy", Animals_Count() > before)) { c.fail("no dummy"); return true; }
        S.net = Animals_NetId(Animals_Count() - 1);
        Hotbar_Bind(3, "weapon_sword");
        gScenarioInput = true;
        gFakeSlot = 3;
        Pin(); LookAtDummy(c);
        return true;
    });
    s.step("the sword in hand", 3.0, [](ScenarioCtx& c) {
        Pin(); LookAtDummy(c);
        if (c.t < 0.3) return false;
        c.check("the sword in hand", terrainTool.heldTool == "weapon_sword", "held '" + terrainTool.heldTool + "'");
        S.cell = SwordCell();
        c.check("a composed copy", S.cell >= 0);
        return true;
    });
    s.step("a landed hit pays Blades", 8.0, [](ScenarioCtx& c) {
        if (!Swing(c)) return false;
        c.eq("one hit", Animals_MeleeHits() - S.hits0, 1);
        c.near("Blades XP: 4 x 1.8^(tier-1) x kFightHits x kHitShare x (damage dealt / max health 40)", Xp("blades") - S.xp0, 4.0 * Skills_CombatXpScale(Creature_Tier("hornhide", 40.0f), Skills_WeaponTier(9.0f)) * kFightHits * kHitShare * std::min(1.0, (double)(S.hp0 - S.hpAtHit) / 40.0) * (double)worldXpRate, 0.1);
        c.eq("no Blunt XP", Xp("blunt"), 0.0);
        c.near("light hit with the bronze sword", S.hp0 - S.hpAtHit, 9.0, 1e-3);
        S.pressFrame = -1;
        LocalSession().skills.ranks["keen_edge"] = 10;
        return true;
    });
    s.step("Keen Edge acts on the swing", 8.0, [](ScenarioCtx& c) {
        if (c.t < 2.0) { Pin(); LookAtDummy(c); return false; } // stamina comes back
        if (!Swing(c)) return false;
        c.near("Keen Edge 10 multiplies the sword's damage stat by 1.2", SkillPlay_MeleeStat("weapon_sword", "damage"), 1.2, 1e-9);
        c.gt("the hit lands for at least 9 x 1.2 (the first hit's bleed may add)", S.hp0 - S.hpAtHit, 9.0 * 1.2 - 1e-3);
        LocalSession().skills.ranks.erase("keen_edge");
        return true;
    });
    s.step("armour pays Armour", 3.0, [](ScenarioCtx& c) {
        gFakeHeld = 0;
        Armour_Dress(survival.worn, "");
        Combat_RefreshArmour(survival, 0.0f);
        const double a0 = Xp("armour");
        Hit(Blow(10.0f));
        c.eq("a bare hit pays no Armour XP", Xp("armour"), a0);
        Armour_Dress(survival.worn, "bronze");
        Combat_RefreshArmour(survival, 0.0f);
        const double base = survival.loadClass == LoadClass::Light ? 4.0 : survival.loadClass == LoadClass::Medium ? 5.0 : 6.0;
        const double a1 = Xp("armour");
        Hit(Blow(10.0f));
        c.near("an armoured hit pays by load class x 1.8 (a 10 damage hit is tier 2)", Xp("armour") - a1, base * 1.8 * (double)worldXpRate, 0.05);
        Armour_Dress(survival.worn, "");
        Combat_RefreshArmour(survival, 0.0f);
        return true;
    });
    s.step("block and parry pay Shields", 3.0, [](ScenarioCtx& c) {
        survival.shieldArcDeg = 60.0f; survival.shieldStops = 0.75f; survival.shieldParryWindow = 0.45f;
        survival.stamina = 100.0f; survival.parryLanded = false;
        DamageEvent e = Blow(10.0f);
        e.hasSource = true;
        e.source = player.position + Vector3Scale(player.forward, 3.0f);
        const double s0 = Xp("shields");
        survival.blocking = true;
        const DamageResult b = Hit(e);
        c.check("blocked", b.blocked);
        c.near("a block pays 3 x 1.8", Xp("shields") - s0, 3.0 * 1.8 * (double)worldXpRate, 0.05);
        const double s1 = Xp("shields");
        survival.blocking = false; survival.parryLanded = false;
        survival.parryStartedAt = SimTime();
        const DamageResult p = Hit(e);
        c.check("parried", p.parried);
        c.near("a parry pays 6 x 1.8", Xp("shields") - s1, 6.0 * 1.8 * (double)worldXpRate, 0.05);
        survival.health = 100.0f;
        gFakeHeld = 0; gScenarioInput = false;
        return true;
    });
}

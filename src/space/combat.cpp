#include "combat.h"
#include "playercues.h"
#include "damagenumbers.h"
#include "fluid.h" // Fluid::BucketKind
#include "playersession.h"
#include "simclock.h"
#include "worldtypes.h"
#include "voxel.h"
#include "scene.h"
#include "tools.h"
#include "hotbar.h"
#include "survival.h"
#include "navigation.h"
#include "gameui.h"
#include "statusbar.h"
#include "net.h"
#include "itemdata.h"
#include "ranged.h"
#include "foci.h"
#include "magic.h"
#include "composed.h"
#include "armour.h"
#include "skillplay.h"
#include "skills.h"
#include "melee.h"
#include "menus.h" // (#3684) settings.hitStop and settings.shakeIntensity
#include "plantedfault.h"
#include "audio.h"
#include "subtitles.h"

#include "raymath.h"
#include "rlgl.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <vector>

// Tunables (#165 first slice; the numbers agreed on the issue).
static constexpr float kBlockCostPerDamage = 1.5f;    // stamina per health point a block stops
static constexpr float kBlockArcCos = 0.5f;           // a block covers +-60 deg around the view (level)
static constexpr float kShieldBlockFraction = 0.75f;  // share of the damage a shield stops
static constexpr float kBlockedKnockback = 0.4f;      // share of the push left through a block
static constexpr float kKnockLift = 2.0f;             // m/s up with a push on the ground: off it, a short hop
static constexpr double kParryRecovery = 0.4;         // (#1776) s after a parry window before the next tap can parry (GUESS)
// (#3688) Repeat-tap anti-spam (GUESS, Sekiro-style, for the user to confirm): each tap within kRepeatTapWindow of the
// previous one degrades the next parry window by kRepeatTapFactor, never below kRepeatTapFloor of the base window.
static constexpr double kRepeatTapWindow = 1.0; // s between taps that count as spam
static constexpr float kRepeatTapFactor = 0.6f; // window x factor per consecutive tap
static constexpr float kRepeatTapFloor = 0.4f;  // never below this share of the base window
static float ParryTapScale(int spam) { return std::max(kRepeatTapFloor, std::pow(kRepeatTapFactor, (float)spam)); }
static constexpr float kParryRefundStamina = 15.0f; // (#3433) Duellist: stamina a landed parry pays back
static bool IsTowerShield(const std::string& id) { return id.find("tower_shield") != std::string::npos; } // (#3688) data file

static bool testHoldBlock = false; // --test-combat: RMB held
static void PickUpGraves(PlayerSession& s);
// (#3465) A grave owner may hold spaces; drop the line ending's '\r' and any padding after it.
static void TrimRight(char* s) {
    const size_t n = strlen(s);
    size_t k = n;
    while (k > 0 && (s[k - 1] == '\r' || s[k - 1] == ' ' || s[k - 1] == '\t')) --k;
    s[k] = '\0';
}

// (#1218) Bucklers, round and tower shields (defense.h); RAYLIBGAME_COMBAT4=0: the wooden shield only, as before.
bool Combat_IsShield(const std::string& id) { return Combat4_On() ? Shield_Of(id) != nullptr : id == "wooden_shield"; }
static const ShieldSpec& ShieldFor(const std::string& id) { static const ShieldSpec* round = Shield_Of("wooden_shield"); const ShieldSpec* s = Shield_Of(id); return s ? *s : *round; }

// (#4024) A break is a sound and a caption, not a toast; first newly-broken slot only, one cue per call.
void Combat_CueArmourBreaks(const ArmourWorn& before, const ArmourWorn& after) {
    for (int i = 0; i < kArmourSlots; ++i) {
        if (!before.id[i].empty() && before.id[i] == after.id[i] &&
            !ArmourStatsOf(before.id[i], before.data[i]).broken() && ArmourStatsOf(after.id[i], after.data[i]).broken()) {
            Audio_Play(Sfx::Error, 0.6f, 0.7f);
            Subtitles_Event(TextFormat("Your %s armour breaks", ArmourSlot_Name((ArmourSlot)i)), true, nullptr, Audio_GetListener());
            break;
        }
    }
}

void Combat_RefreshArmour(SurvivalState& sv, float weaponKg) {
    const ArmourTotals t = Armour_Totals(sv.worn);
    sv.resist = t.res;
    sv.armourPoise = t.poise;
    sv.loadKg = t.weight + std::max(0.0f, weaponKg);
    sv.loadClass = Armour_LoadClassOf(sv.loadKg);
    sv.staminaScale = Armour_StaminaScale(sv.loadClass);
}

// Does RMB already do something with what is in the main hand? Then it keeps doing that, and a shield in the off
// hand does not block: food and feed (eat, #201), fillers (place), buckets, shovels and hoes (till), torches and
// snares (set down), a focus (it casts, #2596).
static bool RmbUsedByHand(const PlayerSession& s) {
    const std::string& held = s.inventory.grid()[Inventory::kGrid + s.hotbar.selected].id;
    if (held.empty()) return false;
    if (Magic_Enabled() && Foci_Find(held) >= 0) return true; // (#2596) a focus: RMB casts, a shield in the off hand does not block
    if (s.terrainTool.holdingItem || TerrainTool_IsFiller(held) || held == "bucket" || Fluid::BucketKind(held) >= 0) return true;
    if (Hotbar_IsLight(held) || Hotbar_IsPlaceable(held)) return true;
    if (Ranged_RmbAims(held)) return true; // (#1221) a throwing stone: RMB aims it
    const ToolType t = ToolOf(held).type;
    return t == ToolType::Hoe; // (its RMB tills; #1085: a shovel no longer does)
}

void Combat_ApplyArmourPerks(SurvivalState& sv, const SkillState& skills) {
    const std::string cls = LoadClass_Name(sv.loadClass); sv.staminaScale *= (float)(Skills_Stat(skills, "armour_load") * Skills_Stat(skills, "armour_" + cls + "_load")); sv.resist.armour *= (float)Skills_Stat(skills, "armour_" + cls + "_flat");
    const float ar = (float)(Skills_Stat(skills, "all_resist") - 1.0); // (#3433) Sentinel: all resistances up by (stat - 1)
    if (ar != 0.0f) for (float& x : sv.resist.r) x = std::max(x, std::min(ArmourTune::kResistCap, x + ar)); // (#3687) a perk raises past the soft cap; never lowers one already above the hard cap
}

void Combat_BlockStepFor(SurvivalState& sv, const SkillState& skills, const std::string& offHandId, bool rmbBlocks, bool rmbDown, float dt, bool announceParry) {
    const double now = SimTime();
    const bool held = rmbBlocks && (rmbDown || testHoldBlock) && sv.stamina > 0.0f && !sv.dead;
    // (#3688) a tap within kRepeatTapWindow of the previous one degrades the next parry window (anti-spam). Only a tap
    // that opens a window refreshes lastParryTapAt (below), so taps that cannot parry do not extend the spam run.
    if (held && !sv.rmbHeld) sv.parrySpam = (now - sv.lastParryTapAt <= kRepeatTapWindow) ? sv.parrySpam + 1 : 0;
    if (Combat4_On()) { const ShieldSpec& sh = ShieldFor(offHandId); sv.shieldStops = sh.stops; sv.shieldArcDeg = sh.arcDeg; sv.shieldParryWindow = (IsTowerShield(offHandId) ? 0.0f : sh.parryWindow) * ParryTapScale(sv.parrySpam); sv.shieldStops = std::min(1.0f, sv.shieldStops + (float)(Skills_Stat(skills, "shields_block") - 1.0)); sv.shieldParryWindow *= (float)Skills_Stat(skills, "shields_parry_window"); }
    // (#1776, user) An RMB tap parries, a hold blocks. The press (or the shield coming into the hand with RMB down) opens
    // the shield's parry window, whether or not RMB stays down; held past the window, or past a parry that landed, it is
    // the block. After each tap a short recovery before the next can parry (no spamming the window).
    // (#3688) a shield whose window is 0 (tower) cannot parry: the hold is a plain block.
    if (held && !sv.rmbHeld) {
        sv.rmbDownAt = now;
        if (Combat4_On() && sv.shieldParryWindow > 0.0f && !Skills_Flag(skills, "no_parry") && now >= sv.parryReadyAt) { // (#3433) keystone drawback
            sv.parryStartedAt = now; sv.parryLanded = false; sv.lastParryTapAt = now;
            sv.parryReadyAt = now + sv.shieldParryWindow + kParryRecovery;
            if (announceParry) StatusBar_Add("parry", sv.shieldParryWindow, "PARRY", GOLD); // (#1776, #1777) the window, draining
        }
    }
    sv.rmbHeld = held;
    sv.parrying = Combat4_On() && !sv.parryLanded && !sv.dead && now - sv.parryStartedAt <= sv.shieldParryWindow + 1e-6;
    // (#3688) A missed tap that opened a window still blocks for a short grace after it closed (GUESS, data), even once released.
    const double tapClosedAt = sv.rmbDownAt + (double)sv.shieldParryWindow;
    const bool missedTap = Combat4_On() && sv.parryStartedAt == sv.rmbDownAt && !sv.parryLanded && !sv.dead && MissedTap_GraceLeft(tapClosedAt, now, Defense_MissedTapGrace()) > 0.0;
    const bool wasBlocking = sv.blocking;
    sv.blocking = ((held && (!Combat4_On() || sv.parryLanded || now - sv.rmbDownAt > sv.shieldParryWindow + 1e-6)) || missedTap) && !Skills_Flag(skills, "no_block"); // (#3433) keystone drawback
    if (sv.blocking && !wasBlocking) sv.blockStartedAt = now;
    // Stamina comes back a second after the last spend. (#3433: the worn set's regen perk)
    if (SimTime() - sv.staminaUsedAt >= DefenseTune::kStaminaRegenDelay) sv.stamina = std::min(DefenseTune::kStaminaMax, sv.stamina + DefenseTune::kStaminaRegenPerSec * dt * (float)Skills_Stat(skills, "armour_" + std::string(LoadClass_Name(sv.loadClass)) + "_stamina_regen"));
}

void Combat_MoveStepFor(SurvivalState& sv, Player& p, const SkillState& skills, const std::string& offHandId, float dt, const PlayerInput& in) {
    if (!Combat4_On() || sv.dead) return;
    const bool moving = in.down(Act::Forward) || in.down(Act::Back) || in.down(Act::Left) || in.down(Act::Right);
    const bool noSprint = Skills_Flag(skills, "no_sprint"); // (#3433) keystone drawback
    p.runMultiplier = noSprint ? 1.0f : 2.0f * (float)Skills_Stat(skills, "sprint_speed"); // (#3433) 2.0f = Player default; sprint_speed scales it
    p.jumpSpeed = 5.0f * (float)Skills_Stat(skills, "jump_speed"); // (#3433) 5.0f = Player default (player.h); jump_speed scales it
    if (in.down(Act::Sprint) && moving && p.grounded && !p.flyMode && !noSprint) { sv.stamina = std::max(0.0f, sv.stamina - DefenseTune::kSprintStamina * dt * sv.staminaScale); sv.staminaUsedAt = SimTime(); }
    if (sv.stamina <= 0.0f && !sv.staminaEmpty) sv.windedLeft = DefenseTune::kWindedTime;
    sv.staminaEmpty = sv.stamina <= 0.0f;
    if (sv.windedLeft > 0.0f) { sv.windedLeft = std::max(0.0f, sv.windedLeft - dt); p.statusSpeed *= DefenseTune::kWindedWalk; }
    if (sv.blocking) p.statusSpeed *= ShieldFor(offHandId).raisedWalk;
    sv.dodgeInvuln = std::max(0.0f, sv.dodgeInvuln - dt);
    // A dodge: double-tap a direction (Settings, on by default), or the dodge key toward the held direction (back if none).
    static const Act kDirs[4] = { Act::Forward, Act::Back, Act::Left, Act::Right };
    int dir = -1;
    if (gDoubleTapDodge) for (int k = 0; k < 4 && dir < 0; ++k) if (in.hit(kDirs[k])) dir = sv.taps.press(k, SimTime());
    if (dir < 0 && in.hit(Act::Dodge)) { dir = 1; for (int k = 0; k < 4; ++k) if (in.down(kDirs[k])) { dir = k; break; } }
    if (dir >= 0 && p.grounded && !p.flyMode && !Skills_Flag(skills, "no_dodge_roll") && p.dodgeLeft <= 0.0f && sv.windedLeft <= 0.0f && sv.stamina >= DefenseTune::kDodgeStamina * sv.staminaScale * (float)Skills_Stat(skills, "dodge_stamina")) { // (#3433) keystone drawback
        const Vector3 flat = Vector3Normalize(Vector3Subtract(p.forward, Vector3Scale(p.up, Vector3DotProduct(p.forward, p.up))));
        const Vector3 side = Vector3CrossProduct(flat, p.up); // the walk's right
        const Vector3 dirs[4] = { flat, Vector3Negate(flat), Vector3Negate(side), side };
        p.dodgeDir = dirs[dir]; p.dodgeLeft = DefenseTune::kDodgeTime; p.dodgeSpeed = DefenseTune::kDodgeDistance * (float)Skills_Stat(skills, "dodge_distance") / DefenseTune::kDodgeTime;
        sv.dodgeInvuln = DefenseTune::kDodgeInvuln;
        sv.stamina -= DefenseTune::kDodgeStamina * sv.staminaScale * (float)Skills_Stat(skills, "dodge_stamina"); sv.staminaUsedAt = SimTime();
        ++sv.dodges;
    }
}

float Combat_WalkSpeedFactor(const SurvivalState& sv) {
    float f = (Combat1_On() && !sv.dead) ? Status_SpeedFactor(sv.status) : 1.0f;
    if (Combat3_On() && Poise_Staggered(sv.poise)) f *= PoiseTune::kPlayerStaggerSlow;
    return f;
}

void Combat_Step(PlayerSession& s, float dt, const PlayerInput& in) {
    SurvivalState& sv = s.survival;
    const auto& h = s.inventory.grid()[Inventory::kGrid + s.hotbar.selected];
    float weaponKg = 0.0f;
    if (const ComposedClass* cc = Composed_Class(h.id)) {
        if (cc->role == "weapon" || cc->role == "both") weaponKg = Composed_Stats(h.id, h.data).weight; // (#1220) only real weapons weigh
    }
    Combat_RefreshArmour(sv, weaponKg);
    Combat_ApplyArmourPerks(sv, s.skills); // (#3358: Armour perks, by the worn set's load class)
    // The block: RMB with a shield in the off hand (and RMB not taken by the main hand or build mode), while stamina lasts.
    s.terrainTool.rmbBlocks = Combat_IsShield(s.inventory.offHand().id) && !s.buildTool.active && !RmbUsedByHand(s);
    Combat_BlockStepFor(sv, s.skills, s.inventory.offHand().id, s.terrainTool.rmbBlocks, in.down(Act::Secondary), dt, &s == &LocalSession());
    // (#1215) Status effects: their damage over time, and chill's slow (frozen: no moving) on the walk speed.
    if (Combat1_On() && !sv.dead) {
        if (sv.status.interrupted) ++sv.shocks; // (#1216) seen by the melee wind-up before Status_Step clears it
        const float dot = Status_Step(sv.status, dt, s.player.inWater, sv.resist);
        if (dot > 0.0f && !sv.invulnerable) { // (#1561)
            sv.health -= dot;
            sv.lastHarm = sv.status.poison > 0.0f ? "poison" : sv.status.burn > 0.0f ? "burn" : "bleed"; // (#844 logs)
        }
    }
    // (#1217) Poise comes back after a rest; a stagger slows the walk.
    if (Combat3_On()) Poise_Step(sv.poise, dt);
    s.player.statusSpeed = Combat_WalkSpeedFactor(sv);
    Combat_MoveStepFor(sv, s.player, s.skills, s.inventory.offHand().id, dt, in);
    PickUpGraves(s);
}

void Combat_CurePoison(PlayerSession& s) { Status_CurePoison(s.survival.status); } // (#1215) a herb, when it exists

static uint32_t gCritState = 0x5eed1234u; // shared crit generator (#3356)
void Crit_Seed(uint32_t seed) { gCritState = seed ? seed : 0x5eed1234u; }
bool Crit_Roll(DamageEvent& e, const CritStats& c, uint32_t& state) {
    if (c.chance <= 0.0f) return false;
    state = state * 1664525u + 1013904223u; // the same LCG as animals.cpp Rand01
    const float u = (state >> 8) * (1.0f / 16777216.0f);
    if (u >= std::min(c.chance, 1.0f)) return false;
    const float k = kCritBaseMultiplier + std::max(c.bonus, 0.0f);
    e.amount *= k; e.extraAmount *= k; e.crit = true; // both components; poise is left alone
    return true;
}
bool Crit_Roll(DamageEvent& e, const CritStats& c) { return Crit_Roll(e, c, gCritState); }
bool Crit_RollAuthoritative(DamageEvent& e, const CritStats& c, bool predicted) { return predicted ? false : Crit_Roll(e, c); }

// (#3433) The defence XP one hit pays, in order: a parry, a block, or a blow the armour stopped.
std::vector<SkillXpEvent> Combat_DefendEvents(const SurvivalState& sv, const DamageEvent& e, const DamageResult& r) {
    const double n = Skills_CombatXpScale(Skills_DamageTier(e.amount), 0);
    std::vector<SkillXpEvent> evs;
    if (r.parried) evs.push_back({ "parry", n });
    else if (r.blocked) evs.push_back({ "block", n });
    if (r.dealt > 0.0f && !r.dodged && !r.parried && e.kind != DamageKind::Other && sv.resist.armour > 0.0f)
        evs.push_back({ std::string("armour_hit_") + LoadClass_Name(sv.loadClass), n });
    return evs;
}

DamageResult Combat_Damage(PlayerSession& s, const DamageEvent& e) {
    const DamageResult r = Combat_DamageFor(s.survival, s.player, e, &s.skills); // (#3433) the defender's skills
    // (#3388) our own player's taken damage floats over its head; only the local session's hits, never a turned-aside one.
    if (&s == &LocalSession() && r.dealt > 0.0f && !r.dodged && !r.parried) {
        float p1 = 0.0f, p2 = 0.0f;
        DamageNumbers_Split(r.dealt, e.amount, e.extraAmount, p1, p2);
        DVec3 local{}; const Planetoid* pb = s.player.bodyLocal(local); // (#3473) the player's body-local spot, as netState reads it: the number turns with the planet
        if (pb) DamageNumbers_Taken(pb->netId, local, e.hasSource, e.hasSource ? pb->toLocalD(e.source) : DVec3{}, p1, e.type, p2, e.extraType);
    }
    // (#3358) The defending skills train on the hits the local player takes: a parry, a block, or a blow the armour stops.
    if (&s == &LocalSession()) { for (const SkillXpEvent& ev : Combat_DefendEvents(s.survival, e, r)) if (gSkillEvent) gSkillEvent(ev.event.c_str(), ev.n, Vector3{}); }
    return r;
}
// (#337) any player's state: the local session's, or a remote player's on a server (its block from its held input).
float Combat_ParryHoldSec(int pingMs) {
    if (pingMs <= 0) return 0.0f;
    return std::min(kParryLatencyCapSec, (float)pingMs * 0.001f);
}
bool Combat_ParryOverlaps(double pressAt, double window, double strikeAt, double hitWindow) {
    return pressAt <= strikeAt + 1e-6 && pressAt + window >= strikeAt - hitWindow - 1e-6;
}
// Away from the source, level with the ground where the player stands.
static Vector3 AwayFromSource(const Player& p, const DamageEvent& e) {
    if (!e.hasSource) return Vector3{ 0, 0, 0 };
    const Vector3 d = (p.position - e.source).toFloat(); // a short difference: fine in float
    const Vector3 away = Vector3Subtract(d, Vector3Scale(p.up, Vector3DotProduct(d, p.up)));
    const float l = Vector3Length(away);
    return l > 1e-4f ? Vector3Scale(away, 1.0f / l) : Vector3{ 0, 0, 0 };
}
// Facing the source: within the shield's arc around the level view.
static bool FacingSource(const SurvivalState& sv, const Player& p, const DamageEvent& e) {
    const Vector3 away = AwayFromSource(p, e);
    if (!e.hasSource || Vector3LengthSqr(away) <= 0.0f) return false;
    const Vector3 fwd = Vector3Normalize(Vector3Subtract(p.forward, Vector3Scale(p.up, Vector3DotProduct(p.forward, p.up))));
    return Vector3DotProduct(fwd, Vector3Negate(away)) >= (Combat4_On() ? cosf(sv.shieldArcDeg * DEG2RAD) : kBlockArcCos);
}
StrikeDefence Combat_DefenceNow(const SurvivalState& sv, const Player& p, const DamageEvent& e) {
    return StrikeDefence{ sv.dodgeInvuln > 0.0f, sv.blocking && FacingSource(sv, p, e), sv.shieldStops };
}
DamageResult Combat_DamageFor(SurvivalState& sv, Player& p, const DamageEvent& e, const SkillState* skills, double seenAt, const StrikeDefence* atStrike) {
    DamageResult r;
    if (sv.dead || sv.invulnerable || e.amount <= 0.0f) return r; // (#1561: creative takes no hits, no knockback)
    if (&sv != &LocalSession().survival) { Combat_RefreshArmour(sv, 0.0f); if (skills) Combat_ApplyArmourPerks(sv, *skills); } // (#3433) the refresh overwrites perk-scaled values: re-apply
    // (#1218) A dodge's invulnerability: the hit passes through.
    // (#3685) A held hit: invulnerable at the strike or now; a parry comes first.
    const bool dodging = Combat4_On() && (sv.dodgeInvuln > 0.0f || (atStrike && atStrike->dodging)) && e.kind != DamageKind::Other;
    if (dodging && !atStrike) { r.dodged = true; return r; }
    float amount = e.amount, push = e.knockback;
    float extra = e.extraAmount;
    if (PlantedFault("combat-damage-half")) amount *= 0.5f; // (#3715) planted fault: every hit lands at half its amount
    const Vector3 away = AwayFromSource(p, e);
    auto facing = [&] { return FacingSource(sv, p, e); };
    // (#1218, #1776) A parry: the tap's window overlaps the attack's live span [t - hitWindow, t] (the window may have just
    // closed as the blow lands), facing it. A melee hit, a bite or a projectile is stopped whole, for no stamina (a melee
    // attacker staggers: animals.cpp). One parry per tap.
    if (Combat4_On() && e.parryable && e.kind != DamageKind::Other && !sv.parryLanded && facing()) {
        if (Combat_ParryOverlaps(sv.parryStartedAt, sv.shieldParryWindow, seenAt >= 0.0 ? seenAt : SimTime(), e.hitWindow)) {
            r.parried = true; ++sv.parries;
            sv.riposteParryAt = SimTime(); // (#3362) Riposte: its window starts when the parry is judged
            if (skills && Skills_Flag(*skills, "parry_refund")) sv.stamina = std::min(DefenseTune::kStaminaMax, sv.stamina + kParryRefundStamina); // (#3433) Duellist
            sv.parryLanded = true; sv.parrying = false;
            if (&sv == &LocalSession().survival) StatusBar_Remove("parry"); // the local player's bar
            return r;
        }
    }
    if (dodging) { r.dodged = true; return r; }
    // A block stops part of a hit it faces while stamina lasts. (#3685) A held hit: the block up now, else the one at the
    // strike; blocking and facing are never taken from different moments. Stamina is one pool, checked and charged now.
    const bool guardNow = sv.blocking && facing(), guarding = guardNow || (atStrike && atStrike->guarding);
    const float guardStops = !Combat4_On() ? kShieldBlockFraction : guardNow || !atStrike ? sv.shieldStops : atStrike->shieldStops;
    if (guarding) {
        {
            const float share = guardStops; // (#3475) the block covers the whole hit, added part included
            const float stopped = (amount + extra) * share;
            const float cost = stopped * kBlockCostPerDamage * sv.staminaScale * (float)(skills ? Skills_Stat(*skills, "block_cost") : 1.0); // (#3433) Counterweight
            if (sv.stamina >= cost) {
                amount *= 1.0f - share;
                extra *= 1.0f - share;
                push *= kBlockedKnockback;
                r.blocked = true;
            } else {
                // Not enough stamina left: the guard breaks, the hit lands whole and the block drops.
                r.guardBroken = true;
                sv.blocking = false;
            }
            sv.stamina = std::max(0.0f, sv.stamina - cost);
            sv.staminaUsedAt = SimTime();
        }
    }
    if (Combat1_On()) { // (#1215) the hit's type through the target's resistances and armour (the 10% floor), then its effect
        if (e.type == DamageType::Energy && p.inWater) amount *= StatusTune::kShockWaterFactor; // shock: x2 in water
        if (e.extraType == DamageType::Energy && p.inWater) extra *= StatusTune::kShockWaterFactor;
        amount = Damage_ApplyEvent(amount, e.type, extra, e.extraType, sv.resist);
        Status_Apply(sv.status, Status_FromHit(e.type, e.status, e.heavy, e.fromBehind, e.kind == DamageKind::Bite));
    } else amount += extra; // (#3368) combat 1 off: the added part still lands, unresisted, as the primary does
    // (#1217) Poise from armour: the hit wears it (a block takes its share off), and broken the player staggers (a short slow,
    // a melee wind-up broken) unless a heavy or two-handed wind-up holds it (hyper-armour).
    if (Combat3_On()) {
        const float pmax = Poise_PlayerMax(sv.resist.armour) + sv.armourPoise;
        if (sv.poise.max != pmax) { const float f = sv.poise.max > 0.0f ? sv.poise.value / sv.poise.max : 1.0f; sv.poise.max = pmax; sv.poise.value = pmax * f; }
        float pd = e.poise > 0.0f ? e.poise : (e.amount + e.extraAmount) * PoiseTune::kAttackPoisePerDamage;
        if (r.blocked) pd *= 1.0f - guardStops;
        if (skills && !e.heavy && Skills_Flag(*skills, "light_stagger_immune")) pd = std::min(pd, std::max(0.0f, sv.poise.value - 1e-3f)); // (#3433) Living Fortress: light hits wear poise, never stagger (Poise_Hit staggers at poise <= 0; the clamp leaves a sliver)
        if (Poise_Hit(sv.poise, pd, e.heavy, false, sv.hyperArmour, PoiseTune::kPlayerStaggerTime).staggered) { ++sv.staggers; r.staggered = true; }
    }
    sv.health -= amount;
    sv.hitDamageTaken += amount;
    sv.lastHarm = "hit"; // (#844)
    sv.lastHitAt = SimTime();
    sv.lastHitStrength = std::min(1.0f, amount / 20.0f);
    r.dealt = amount;
    if (r.dealt > 0.0f && e.kind != DamageKind::Other) { // (#1220) every worn piece wears a point per hit; a worn-out piece protects nothing
        const ArmourWorn before = sv.worn;
        if (Armour_AddWear(sv.worn, 1) && &sv == &LocalSession().survival) Combat_CueArmourBreaks(before, sv.worn); // (#4024) a break is a sound and a caption, not a toast; local session only
    }
    r.killed = sv.health <= 0.0f; // Survival_Update turns this into a death on its next step
    if (push > 0.0f && Vector3LengthSqr(away) > 0.0f && !p.flyMode)
        p.pendingPush = Vector3Add(p.pendingPush, Vector3Add(Vector3Scale(away, push), Vector3Scale(p.up, kKnockLift)));
    return r;
}

// Death losses by difficulty (#165). Peaceful and normal keep the inventory with a small loss; hard leaves all of it in
// a grave at the death spot. Easy (#3278) loses like normal, without a grave. Graves are world state (any player who
// died), kept until emptied, and saved.
struct Grave {
    std::string body;
    DVec3 local{};                   // feet at death, body-local (double: planet scale)
    std::string name;                // its waypoint ("Grave 1", ...)
    std::vector<InvSlot> items;      // what it holds; off-hand items go back to the off hand
    int offHand = -1;                // index in items of the off hand's, -1 none
    // A pile of items the player dropped (#564: a stack let go outside the inventory window) rather than a grave: no
    // waypoint, drawn as a small bundle, and picked up only once the player has walked away from it and comes back
    // (`armed`), so dropping something to make room doesn't take it straight back.
    bool dropped = false, armed = true;
    // Multiplayer (#804): whose it is ("" single player: anyone's), when they died and when anyone of their team was last
    // online (wall clock, s), a stable id (the replication's) and its stone (0 cross, 1 headstone, 2 monolith).
    std::string owner;
    int64_t diedAt = 0, ownerSeen = 0;
    uint32_t id = 0;
    uint8_t style = 0;
};
static std::vector<Grave> graves;
static int graveCounter = 0;
static uint32_t dropCounter = 0; // (#1852) dropped piles' ids (0x80000000 | n); a load moves it past the ids it read
// Loading (#1852, #1856 M19): what the last grave or pile line kept (its grave_mp / dropped_mp line follows; none: left out)
enum class LoadedLast : uint8_t { None, Grave, Pile };
static LoadedLast lastLoaded = LoadedLast::None;
static std::vector<std::pair<size_t, int64_t>> loadedFresh; // (#3802) a grave_fresh line, for the grave or pile line after it
static uint32_t graveVersion = 1;          // bumps on every change of the grave set (the server resends its list)
static constexpr double kGraveReach = 2.5; // m: walking up to it takes everything back
static constexpr double kDropMerge = 1.0;  // m: a drop this close to an unarmed pile joins it
static int64_t WallNow() { return (int64_t)time(nullptr); }

uint8_t Combat_GraveStyle(const std::string& body, const DVec3& local, uint32_t id) {
    // Seeded by where and which it is: every machine (and every reload) picks the same stone.
    uint64_t h = 1469598103934665603ull;
    auto mix = [&](uint64_t v) { h ^= v; h *= 1099511628211ull; };
    for (char c : body) mix((uint8_t)c);
    mix((uint64_t)llround(local.x * 10.0)); mix((uint64_t)llround(local.y * 10.0)); mix((uint64_t)llround(local.z * 10.0)); mix(id);
    h ^= h >> 29;
    return (uint8_t)(h % 3);
}

bool Combat_SameTeam(const std::string& a, const std::string& b) {
    if (a == b) return true;
    return gSameTeam ? gSameTeam(a, b) : false; // teams: #343
}

bool Combat_CanLoot(const std::string& owner, int64_t diedAt, const std::string& who, int64_t now, bool inOwnerClaim) {
    if (owner.empty() || Combat_SameTeam(owner, who)) return true;
    return !inOwnerClaim && now - diedAt >= kGraveOpenToAllSeconds;
}

void Combat_OnDeath(PlayerSession& s) { Combat_OnDeathFor(s.inventory, &s.toolWear, s.player, std::string(), DeathDrops::Difficulty, true); }

bool Combat_OnDeathFor(Inventory& inv, ToolWearState* wear, const Player& p, const std::string& owner, DeathDrops mode, bool local) {
    auto& cells = inv.grid();
    if (mode == DeathDrops::Keep) { if (local) GameUI_Toast("You kept everything you carried"); return false; }
    if ((mode == DeathDrops::Grave || worldDifficulty == 2) && p.nearest) {
        Grave g;
        g.body = p.nearest->name;
        g.local = p.nearest->toLocalD(p.position);
        for (int i = 0; i < Inventory::kCells; ++i) {
            if (cells[i].empty()) continue;
            if (i == Inventory::kOffHand) g.offHand = (int)g.items.size();
            g.items.push_back(cells[i]);
            if (cells[i].hasData()) inv.takeInstance(i); // (#1446) logged for a remote player's client, record kept in the grave
            else cells[i] = InvSlot{};
        }
        if (g.items.empty()) return false;
        g.id = (uint32_t)++graveCounter;
        g.name = owner.empty() ? std::string(TextFormat("Grave %d", graveCounter)) : owner + "'s grave " + std::to_string(graveCounter);
        g.owner = owner;
        g.diedAt = g.ownerSeen = WallNow();
        g.style = Combat_GraveStyle(g.body, g.local, g.id);
        if (local) {
            const DVec3 l = g.local;
            Nav_AddWaypoint(g.body, Vector3{ (float)l.x, (float)l.y, (float)l.z }, g.name, false); // normalised there
            GameUI_Toast(TextFormat("Everything you carried lies in your grave (%s, marked on the compass)", g.name.c_str()));
        }
        graves.push_back(std::move(g));
        ++graveVersion;
        return true;
    }
    // Peaceful and normal: each tool wears by a tenth of its life (never past breaking); on normal each resource kind
    // also loses a tenth of its combined total (inventory plus every held pack, open or closed), rounded down to
    // whole units. The loss is taken inventory first, then open packs, then closed packs; a pack item is never removed.
    uint32_t open[kActivePacks] = {};
    const int openCount = inv.openPacks(open);
    std::vector<uint32_t> closed; // held pack handles not open, in slot order
    if (inv.packs) for (const InvSlot& s : cells) {
        if (s.empty() || !s.hasData()) continue;
        const uint32_t num = Pack_Number(s.data);
        if (num && std::find(open, open + openCount, num) == open + openCount && std::find(closed.begin(), closed.end(), num) == closed.end()
            && inv.packs->packs.count(num)) closed.push_back(num);
    }
    int lost = 0;
    for (int i = 0; i < Inventory::kCells; ++i) {
        InvSlot& c = cells[i];
        if (c.empty()) continue;
        if (KindOf(c.id) == ItemKind::Tool) {
            const int max = ToolDurability(ToolOf(c.id));
            if (max > 0 && wear) { int& u = wear->used[c.id]; u = std::min(u + max / 10, max - 1); }
        }
    }
    if (worldDifficulty != 0) {
        // Distinct Resource ids in first-seen order: inventory ascending, then open packs, then closed packs.
        std::vector<std::string> ids;
        auto note = [&](const std::string& id) {
            if (!id.empty() && KindOf(id) == ItemKind::Resource && std::find(ids.begin(), ids.end(), id) == ids.end()) ids.push_back(id);
        };
        for (const InvSlot& c : cells) if (!c.empty() && !c.hasData()) note(c.id); // a pack record is a handle, not a stack
        for (int k = 0; k < openCount; ++k) for (const PackCell& c : inv.packs->packs.at(open[k]).cells) if (!c.id.empty()) note(c.id);
        for (const uint32_t n : closed) for (const PackCell& c : inv.packs->packs.at(n).cells) if (!c.id.empty()) note(c.id);
        auto takeFromPacks = [&](const std::vector<uint32_t>& packs, const std::string& id, int64_t& take) {
            for (const uint32_t n : packs) {
                for (PackCell& c : inv.packs->packs.at(n).cells) {
                    if (take <= 0) break;
                    if (c.id != id) continue;
                    const int64_t d = std::min(take, c.centi); c.centi -= d; take -= d;
                    if (c.centi <= 0) c = PackCell{};
                }
                if (take <= 0) break;
            }
        };
        for (const std::string& id : ids) {
            int64_t total = 0;
            for (const InvSlot& c : cells) if (c.id == id && !c.hasData()) total += c.centi;
            for (int k = 0; k < openCount; ++k) for (const PackCell& c : inv.packs->packs.at(open[k]).cells) if (c.id == id) total += c.centi;
            for (const uint32_t n : closed) for (const PackCell& c : inv.packs->packs.at(n).cells) if (c.id == id) total += c.centi;
            const int64_t units = total / 1000; // a tenth of centi, floored to whole units (100 centi each)
            if (units <= 0) continue;
            int64_t take = units * 100;
            lost += (int)units;
            for (InvSlot& c : cells) { // inventory ascending first
                if (take <= 0) break;
                if (c.id != id || c.hasData()) continue;
                const int64_t d = std::min(take, c.centi); c.centi -= d; take -= d;
                if (c.centi <= 0) c = InvSlot{};
            }
            if (take > 0) takeFromPacks(std::vector<uint32_t>(open, open + openCount), id, take); // then open packs
            if (take > 0) takeFromPacks(closed, id, take); // then closed packs
        }
    }
    if (local) GameUI_Toast(lost > 0 ? TextFormat("You lost %d items and your tools took wear", lost) : "Your tools took wear");
    return false;
}

static void PickUpGraves(PlayerSession& s) {
    if (gNetRole == NetRole::Client) return; // (#804) the server picks up for us; our list is only its mirror
    if (s.player.nearest) Combat_PickUpGravesFor(s.player.nearest->name, s.player.nearest->toLocalD(s.player.position), s.inventory, std::string(), s.survival.dead, true);
}

bool Combat_PickUpGravesFor(const std::string& body, const DVec3& me, Inventory& inv, const std::string& who, bool dead, bool local) {
    if (body.empty() || dead) return false;
    const int64_t now = WallNow();
    bool moved = false, fromGrave = false; // (#5252: a grave's cue, not a dropped pile's)
    for (size_t gi = 0; gi < graves.size();) {
        Grave& g = graves[gi];
        const bool near = g.body == body && (g.local - me).length() <= kGraveReach;
        // A dropped pile waits until its dropper has walked away from it (the dropper's own walk arms it: on a server another
        // player's pass must not, #865); anyone else may take it 2 s after the drop, as in Minecraft.
        if (g.dropped && !g.armed) {
            if (who == g.owner) { if (!near) g.armed = true; ++gi; continue; }
            if (now - g.diedAt < 2) { ++gi; continue; }
        }
        if (!near) { ++gi; continue; }
        // (#804) whose: the owner and their team at once, others after 15 minutes and never inside the owner's team claim
        if (!g.dropped && !Combat_CanLoot(g.owner, g.diedAt, who, now, gInOwnerTeamClaim && gInOwnerTeamClaim(g.owner, g.body, g.local))) { ++gi; continue; }
        auto& cells = inv.grid();
        std::vector<InvSlot> left;
        bool full = false; // something stays for want of room (not by the pickup filter)
        for (size_t i = 0; i < g.items.size(); ++i) {
            const InvSlot& it = g.items[i];
            if ((int)i == g.offHand && cells[Inventory::kOffHand].empty()) {
                cells[Inventory::kOffHand] = it; moved = true;
                if (it.hasData() && inv.journal) inv.instanceLog.push_back({ it.id, +1, it.data, {} }); // (#1446)
                continue;
            }
            if (it.hasData()) { // (#1446) that one item back, record and all; no room: it stays in the grave
                if (!g.dropped) ++inv.muted;
                const int cell = inv.addInstance(it.id, it.data, it.heat);
                if (!g.dropped) --inv.muted;
                inv.overflowed = false;
                if (cell >= 0) moved = true; else { left.push_back(it); full = true; }
                continue;
            }
            if (!g.dropped) ++inv.muted; // a grave: no pickup feed line per stack (a dropped pile shows them)
            // (#5637) a dropped pile keeps what the pickup filter leaves; a grave gives everything back
            const double take = g.dropped ? inv.wanted(it.id, it.amount()) : it.amount();
            const double unfit = inv.addAmount(it.id, take, 0.0f, true, it.freshLeft); // (#3802) no fresher than it went in
            const double rest = it.amount() - take + unfit;
            if (unfit > 0.0) full = true;
            if (!g.dropped) --inv.muted;
            inv.overflowed = false;
            if (rest < it.amount()) moved = true;
            if (llround(rest * 100.0) > 0) { left.push_back(it); left.back().centi = (int64_t)llround(rest * 100.0); } // (#3802) with its freshness
        }
        if (!g.dropped && (left.empty() || g.items.size() != left.size())) fromGrave = true;
        if (left.empty()) {
            if (!g.dropped && local) {
                Nav_RemoveWaypoint(g.body, g.name);
                GameUI_Toast(TextFormat("You took everything back from %s", g.name.c_str()));
            }
            ++graveVersion; // (a dropped pile too: clients see it go, #865)
            graves.erase(graves.begin() + gi);
            continue;
        }
        if (g.items.size() != left.size()) ++graveVersion;
        g.items = std::move(left); g.offHand = -1;
        if (local && full) {
            if (g.dropped) GameUI_Toast("No room: the rest stays on the ground");
            else GameUI_Toast(TextFormat("No room for the rest: %d stacks stay in %s", (int)g.items.size(), g.name.c_str()));
        }
        if (g.dropped) g.armed = false; // again after walking away
        ++gi;
    }
    if (fromGrave && moved && local) PlayerCue_Play(PlayerCue::GravePickup);
    return moved;
}

int Combat_UpdateGraveOwners(const std::vector<std::string>& online, int64_t now) {
    int removed = 0;
    for (size_t gi = 0; gi < graves.size();) {
        Grave& g = graves[gi];
        if (g.dropped || g.owner.empty()) { ++gi; continue; }
        for (const std::string& n : online) if (Combat_SameTeam(g.owner, n)) { g.ownerSeen = now; break; }
        if (now - g.ownerSeen > kGraveDecaySeconds) {
            for (const InvSlot& it : g.items) if (const uint32_t pk = Pack_Number(it.data)) Packs_Host().lose(pk, "grave decayed"); // (#5638)
            graves.erase(graves.begin() + gi); ++removed; ++graveVersion; continue;
        }
        ++gi;
    }
    return removed;
}

void Combat_SpoilPiles(int64_t dtTicks) { // (#3802)
    for (Grave& g : graves) {
        if (!g.dropped) continue; // a grave holds its food as it was
        for (InvSlot& s : g.items) {
            // Untracked food (an older save's pile, a drop without an age) starts at its full shelf life, as in a chest.
            if (s.freshLeft < 0 && gFoodShelfDays) if (const int days = gFoodShelfDays(s.id); days > 0) s.freshLeft = days * Inventory::kTicksPerDay;
            if (SpoilStack(s, dtTicks)) ++graveVersion; // (clients colour the bundle by what it holds)
        }
    }
}

int Combat_TestGraveOffHand(size_t index) { return index < graves.size() ? graves[index].offHand : -1; }

std::vector<GraveInfo> Combat_GraveList() {
    std::vector<GraveInfo> out;
    for (const Grave& g : graves) {
        GraveInfo gi{ g.id, g.body, g.local, g.owner, g.name, g.style, g.diedAt };
        if (g.dropped) { // (#865) dropped piles too, with what they hold for their bundle's colours
            gi.dropped = true;
            for (size_t k = 0; k < g.items.size() && k < 3; ++k) gi.items.push_back(g.items[k].id);
        }
        out.push_back(std::move(gi));
    }
    return out;
}

uint32_t Combat_GraveVersion() { return graveVersion; }

void Combat_TestAddGrave(const std::string& body, const DVec3& local, uint8_t style, const std::string& owner) {
    Grave g;
    g.body = body; g.local = local; g.owner = owner; g.style = style % 3;
    g.id = (uint32_t)++graveCounter; g.name = TextFormat("Grave %d", graveCounter);
    g.diedAt = g.ownerSeen = WallNow();
    g.items.push_back(InvSlot{ "stone", 100 });
    graves.push_back(std::move(g));
    ++graveVersion;
}

void Combat_SetGraveMirror(const std::vector<GraveInfo>& list, const std::string& me) {
    // A client: the server's graves and dropped piles (#865: everyone's, drawn here; the server picks them up) replace ours.
    // New graves of our own or our team's get a waypoint (and our own a toast); ones gone lose theirs.
    std::vector<Grave> before;
    for (Grave& g : graves) if (!g.dropped) before.push_back(std::move(g));
    graves.clear();
    auto mine = [&](const std::string& owner) { return !owner.empty() && Combat_SameTeam(owner, me); };
    for (const GraveInfo& gi : list) {
        Grave g;
        g.id = gi.id; g.body = gi.body; g.local = gi.local; g.owner = gi.owner; g.name = gi.name; g.style = gi.style % 3; g.diedAt = gi.diedAt;
        if (gi.dropped) {
            g.dropped = true;
            for (const std::string& id : gi.items) g.items.push_back(InvSlot{ id, 100 }); // (for its colours: the server has the amounts)
            graves.push_back(std::move(g));
            continue;
        }
        const bool known = std::any_of(before.begin(), before.end(), [&](const Grave& b) { return b.id == gi.id; });
        if (!known && mine(g.owner)) {
            Nav_AddWaypoint(g.body, Vector3{ (float)g.local.x, (float)g.local.y, (float)g.local.z }, g.name, false);
            if (g.owner == me) GameUI_Toast(TextFormat("Everything you carried lies in your grave (%s, marked on the compass)", g.name.c_str()));
        }
        graves.push_back(std::move(g));
    }
    for (const Grave& b : before) {
        const bool still = std::any_of(list.begin(), list.end(), [&](const GraveInfo& gi) { return gi.id == b.id; });
        if (!still && mine(b.owner)) Nav_RemoveWaypoint(b.body, b.name);
    }
    ++graveVersion;
}

int Combat_GraveCount() { return (int)std::count_if(graves.begin(), graves.end(), [](const Grave& g) { return !g.dropped; }); }

bool Combat_GraveMark(const std::string& body, const std::string& name, std::string& label) {
    for (const Grave& g : graves) {
        if (g.dropped || g.body != body || g.name != name) continue;
        label = g.name;
        if (!g.owner.empty()) { // (#828) multiplayer: the owner's team alone until kGraveOpenToAllSeconds after the death
            const int64_t left = g.diedAt + kGraveOpenToAllSeconds - WallNow();
            label += left > 0 ? TextFormat(", open to all in %lld min", (long long)((left + 59) / 60)) : ", open to all";
        }
        return true;
    }
    return false;
}


// (#1225) Thieves: the nearest dropped pile (not a grave) within `radius` of `at` on `body`; and taking one (its items into `out`).
// (#5638) Never a pile with a pack: what a thief carries is not saved, so a reload would lose the pack.
static bool ThiefMayTake(const Grave& g) {
    return g.dropped && std::none_of(g.items.begin(), g.items.end(), [](const InvSlot& it) { return Pack_Number(it.data) != 0; });
}

bool Combat_PileNear(const std::string& body, Vector3 at, float radius, Vector3& pileAt) {
    double best = radius;
    bool found = false;
    for (const Grave& g : graves) {
        if (!ThiefMayTake(g) || g.body != body) continue;
        const double d = (g.local - DVec3(at)).length();
        if (d < best) { best = d; pileAt = g.local.toFloat(); found = true; }
    }
    return found;
}

bool Combat_TakePileNear(const std::string& body, Vector3 at, float radius, std::vector<InvSlot>& out) {
    int bestI = -1; double best = radius;
    for (size_t i = 0; i < graves.size(); ++i) {
        const Grave& g = graves[i];
        if (!ThiefMayTake(g) || g.body != body) continue;
        const double d = (g.local - DVec3(at)).length();
        if (d < best) { best = d; bestI = (int)i; }
    }
    if (bestI < 0) return false;
    out.insert(out.end(), graves[bestI].items.begin(), graves[bestI].items.end());
    graves.erase(graves.begin() + bestI);
    ++graveVersion;
    return true;
}

bool Combat_DropFor(const std::string& body, const DVec3& at, const InvSlot& stack, const std::string& who) {
    if (stack.empty() || body.empty()) return false;
    ++graveVersion; // (#865: a server's clients see it)
    for (Grave& g : graves) // onto a pile this player just dropped here
        if (g.dropped && !g.armed && g.owner == who && g.body == body && (g.local - at).length() < kDropMerge) {
            auto it = std::find_if(g.items.begin(), g.items.end(), [&](const InvSlot& c) { return c.id == stack.id && !c.hasData() && !stack.hasData(); }); // (#1730) a record never merges
            if (it != g.items.end()) { it->freshLeft = MixFresh(it->centi, it->freshLeft, stack.centi, stack.freshLeft); it->centi += stack.centi; } // (#3802)
            else g.items.push_back(stack);
            g.diedAt = WallNow();
            return true;
        }
    Grave g;
    g.body = body;
    g.local = at;
    g.items.push_back(stack);
    g.dropped = true; g.armed = false;
    g.owner = who; g.diedAt = WallNow();          // who dropped it, and when (others may take it 2 s later)
    g.id = 0x80000000u | ++dropCounter;           // (apart from graves' ids, which also number their names)
    graves.push_back(std::move(g));
    return true;
}

bool Combat_Drop(PlayerSession& s, const InvSlot& stack) {
    if (stack.empty() || !s.player.nearest) return false;
    if (gNetRole == NetRole::Client) { // (#865) the server drops it from the inventory it keeps; its delta takes it from ours
        if (!gDropRequest) return false;
        ++s.inventory.muted; // (back first, as MachineAct_Insert; #1730: an item with a record goes back as itself)
        if (stack.hasData()) s.inventory.addInstance(stack.id, stack.data, stack.heat); else s.inventory.addAmount(stack.id, stack.amount(), stack.heat);
        --s.inventory.muted;
        gDropRequest(stack.id, stack.centi, stack.data);
        return true;
    }
    return Combat_DropFor(s.player.nearest->name, s.player.nearest->toLocalD(s.player.position), stack, std::string()); // (at the feet)
}

int Combat_DroppedPiles() { return (int)graves.size() - Combat_GraveCount(); }

// (#3684) Trauma camera shake, local view only: hits add trauma (0..1 by damage), trauma decays, the camera
// shakes with smooth noise on small yaw/pitch/roll offsets, amplitude trauma^2 times the intensity scale.
// Tuning numbers are GUESS: the reviewer plays it before merging.
static constexpr float kTraumaDecay = 1.4f;     // (#3684) trauma lost per second (GUESS: full drains in ~0.7 s)
static constexpr float kShakeMaxAngle = 0.010f; // (#3684) rad per axis at trauma 1, Normal (GUESS: ~0.6 deg)
static constexpr float kShakeScales[4] = { 0.0f, 0.5f, 1.0f, 1.5f }; // (#3684) Off, Low, Normal, High (GUESS)

// (#3684) Trauma state and math, pure so a unit test pins it: add clamps trauma to 0..1, step decays it linearly,
// offset(t) is smooth noise (two sines, in [-1,1]) per axis times kShakeMaxAngle * scale * trauma^2.
struct TraumaShake {
    float trauma = 0.0f, scale = 1.0f; // trauma 0..1; scale: the intensity setting's multiplier (0: off)
    void add(float v) { trauma = std::clamp(trauma + v, 0.0f, 1.0f); }
    void step(float dt) { trauma = std::max(0.0f, trauma - kTraumaDecay * dt); }
    Vector3 offset(float t) const {
        auto noise = [](float x, float f1, float f2, float ph) { return 0.6f * sinf(x * f1 + ph) + 0.4f * sinf(x * f2 + 2.7f * ph); }; // rad/s below (GUESS)
        const float a = kShakeMaxAngle * scale * trauma * trauma;
        return Vector3{ a * noise(t, 71.0f, 97.0f, 0.3f), a * noise(t, 53.0f, 89.0f, 1.7f), a * noise(t, 61.0f, 83.0f, 2.9f) }; // x yaw, y pitch, z roll (rad)
    }
};

static TraumaShake gTrauma;                              // (#3684) the local player's trauma; Combat_Reset clears it
static double gTraumaAt = -1e9, gTraumaHitAt = -1e9;      // (#3684) last stepped sim time; last hit taken seen

// Hit feel (#165, #3684), the local view only: hits taken add trauma (0..1 by damage) that decays over time;
// the camera shakes with smooth noise on small yaw/pitch/roll offsets, amplitude trauma^2 times the intensity
// setting (Reduce motion or Off still turns it off). Combat_HitStop below freezes the held tool (the sim never sees it).
void Combat_ShakeCamera(Scene& world, const PlayerSession& s, bool reduceMotion) {
    const double now = SimTime();
    gTrauma.step((float)std::clamp(now - gTraumaAt, 0.0, 0.1)); // this frame's dt, capped after a pause
    gTraumaAt = now;
    if (s.survival.lastHitAt > gTraumaHitAt && s.survival.lastHitStrength > 0.0f) { // a hit taken since the last frame
        gTraumaHitAt = s.survival.lastHitAt;
        gTrauma.add(s.survival.lastHitStrength); // trauma by damage: lastHitStrength is 0..1 (20 damage = 1, set at combat.cpp:285)
    }
    gTrauma.scale = kShakeScales[std::clamp(settings.shakeIntensity, 0, 3)];
    if (reduceMotion || gTrauma.scale <= 0.0f || gTrauma.trauma <= 0.0f) return;
    const Vector3 o = gTrauma.offset((float)now); // rad, small angles: x yaw, y pitch, z roll
    const float dist = Vector3Distance(world.camera.position, world.camera.target);
    const Vector3 fwd = Vector3Normalize(Vector3Subtract(world.camera.target, world.camera.position));
    const Vector3 right = Vector3Normalize(Vector3CrossProduct(fwd, world.camera.up));
    const Vector3 up = Vector3Normalize(Vector3CrossProduct(right, fwd));
    const Vector3 turned = Vector3Add(fwd, Vector3Add(Vector3Scale(right, o.x), Vector3Scale(up, o.y))); // small-angle turn
    world.camera.target = Vector3Add(world.camera.position, Vector3Scale(Vector3Normalize(turned), dist));
    world.camera.up = Vector3Normalize(Vector3Add(world.camera.up, Vector3Scale(right, o.z))); // roll tilt
}

// (#3684) The hit-stop's length in seconds. GUESS: a 40 ms floor, +2 ms per damage point, +15 ms per kg, capped at
// 160 ms; the intensity setting scales it (Off 0, Low 0.5, Normal 1, High 1.5).
static float HitStopSeconds(float damage, float massKg, int intensity) {
    const float f[4] = { 0.0f, 0.5f, 1.0f, 1.5f };
    const float ms = std::clamp(40.0f + damage * 2.0f + massKg * 15.0f, 40.0f, 160.0f);
    return ms * 0.001f * f[std::clamp(intensity, 0, 3)];
}

// (#3684) Held item's mass in kg: composed -> Composed_Stats weight (#1220); else class poise x 0.1 (GUESS).
static float HeldMassKg(const PlayerSession& s) {
    const auto& h = s.inventory.grid()[Inventory::kGrid + s.hotbar.selected];
    if (const ComposedClass* cc = Composed_Class(h.id))
        if (cc->role == "weapon" || cc->role == "both") return Composed_Stats(h.id, h.data).weight;
    return Weapon_Spec(Weapon_ClassOf(h.id)).poise * 0.1f;
}

bool Combat_HitStop(const PlayerSession& s, bool reduceMotion) {
    if (reduceMotion) return false;
    const double t = SimTime() - s.survival.lastHitAt, dealt = SimTime() - s.survival.lastDealtAt; // (#1216)
    const auto& h = s.inventory.grid()[Inventory::kGrid + s.hotbar.selected];
    // (#3684) Hit landed: held weapon's damage and mass; hit taken: strength (20 damage = 1, survival.h:75).
    const float rec = s.survival.lastDealtDamage; // (#3758) the damage actually dealt (0: resisted); negative: none recorded
    const float durDealt = HitStopSeconds(rec >= 0.0f ? rec : Weapon_BaseDamage(h.id, h.data), HeldMassKg(s), settings.hitStop);
    const float durTaken = HitStopSeconds(s.survival.lastHitStrength * 20.0f, 0.0f, settings.hitStop);
    return (t >= 0.0 && t < durTaken && s.survival.lastHitStrength > 0.0f) || (dealt >= 0.0 && dealt < durDealt);
}

void Combat_DrawGraves(Scene& world) {
    // A small cairn of stones with a red marker on top, drawn in the body's frame (double anchor: no jitter at 60 km).
    for (const Grave& g : graves) {
        Planetoid* b = nullptr;
        for (auto& o : world.objects) if (auto* pb = dynamic_cast<Planetoid*>(o.get()); pb && pb->name == g.body) { b = pb; break; }
        if (!b) continue;
        const Matrix m = b->localModel(g.local, world.renderOrigin);
        const Vector3 at = { m.m12, m.m13, m.m14 }; // the anchor in render space
        if (Vector3Distance(at, world.camera.position) > 300.0f) continue;
        const DVec3 l = g.local;
        const Vector3 up = Vector3Normalize(Vector3{ (float)l.x, (float)l.y, (float)l.z });
        rlDrawRenderBatchActive();
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(m));
        if (g.dropped) { // a small bundle in the colours of what it holds (up to three stacks shown)
            for (size_t i = 0; i < g.items.size() && i < 3; ++i) {
                const ItemDef* d = itemDB.find(g.items[i].id);
                const float a = (float)i * 2.1f;
                const Vector3 side = Vector3Normalize(Vector3Perpendicular(up));
                const Vector3 off = Vector3Add(Vector3Scale(up, 0.12f + 0.1f * (float)i),
                                               Vector3Scale(Vector3RotateByAxisAngle(side, up, a), i ? 0.12f : 0.0f));
                DrawCube(off, 0.22f, 0.22f, 0.22f, d ? d->color : Color{ 150, 120, 80, 255 });
                DrawCubeWires(off, 0.22f, 0.22f, 0.22f, Color{ 40, 30, 20, 255 });
            }
            rlDrawRenderBatchActive();
            rlPopMatrix();
            continue;
        }
        // (#804, user 2026-11-18: "a simple stone cross / headstone / monolith, randomly picked") - plain stone, its kind and
        // its turn seeded by the grave (every machine draws the same one). A frame with y = up, turned about it.
        const Vector3 side0 = Vector3Normalize(Vector3Perpendicular(up));
        const float turn = (float)((g.id * 2654435761u) % 360u) * DEG2RAD;
        const Vector3 side = Vector3RotateByAxisAngle(side0, up, turn), fwd = Vector3CrossProduct(side, up);
        const Matrix basis = { side.x, up.x, fwd.x, 0.0f, side.y, up.y, fwd.y, 0.0f, side.z, up.z, fwd.z, 0.0f, 0.0f, 0.0f, 0.0f, 1.0f };
        rlMultMatrixf(MatrixToFloat(basis));
        const Color stone = { 128, 126, 122, 255 }, stoneLight = { 150, 148, 143, 255 }, edge = { 70, 68, 66, 255 };
        auto block = [&](Vector3 at, Vector3 size, Color c) { DrawCubeV(at, size, c); DrawCubeWiresV(at, size, edge); };
        switch (g.style % 3) {
            case 0: // a stone cross on a low plinth
                block({ 0.0f, 0.02f, 0.0f }, { 0.42f, 0.16f, 0.3f }, stone);
                block({ 0.0f, 0.55f, 0.0f }, { 0.14f, 1.0f, 0.12f }, stoneLight);
                block({ 0.0f, 0.78f, 0.0f }, { 0.56f, 0.13f, 0.12f }, stoneLight);
                break;
            case 1: // a headstone: a slab, stepped narrower at the top, on a base
                block({ 0.0f, 0.02f, 0.0f }, { 0.78f, 0.14f, 0.34f }, stone);
                block({ 0.0f, 0.42f, 0.0f }, { 0.62f, 0.68f, 0.14f }, stoneLight);
                block({ 0.0f, 0.81f, 0.0f }, { 0.44f, 0.12f, 0.14f }, stoneLight);
                break;
            default: // a monolith: a tall rough block with a smaller cap
                block({ 0.0f, 0.62f, 0.0f }, { 0.36f, 1.36f, 0.32f }, stone);
                block({ 0.0f, 1.35f, 0.0f }, { 0.26f, 0.12f, 0.24f }, stoneLight);
                break;
        }
        rlDrawRenderBatchActive();
        rlPopMatrix();
    }
}

void Combat_Reset() { graves.clear(); loadedFresh.clear(); graveCounter = 0; dropCounter = 0; gTrauma = TraumaShake{}; gTraumaAt = -1e9; gTraumaHitAt = -1e9; } // (#3684) a new world: no trauma

// (#1730) A pile's or grave's item as one save token: "id", or "id|record" for an item with its own data (ItemData
// records hold no spaces or '|'; older saves have only the id, so they still load).
static std::string SavedItemToken(const InvSlot& it) { return it.hasData() ? it.id + "|" + it.data : it.id; }

// (#3802) The food freshness of a grave's or pile's items: a line of its own before it, "grave_fresh n (index ticks)*n"
// (index: the item's place on the line that follows, so an item left out on load shifts nothing).
static void SaveFresh(FILE* f, const std::vector<InvSlot>& items) {
    size_t n = 0;
    for (const InvSlot& it : items) n += it.freshLeft >= 0;
    if (n == 0) return;
    fprintf(f, "grave_fresh %zu", n);
    for (size_t i = 0; i < items.size(); ++i) if (items[i].freshLeft >= 0) fprintf(f, " %zu %lld", i, (long long)items[i].freshLeft);
    fprintf(f, "\n");
}

void Combat_Save(FILE* f) {
    fprintf(f, "grave_counter %d\n", graveCounter);
    for (const Grave& g : graves) {
        SaveFresh(f, g.items); // (#3802)
        if (g.dropped) { // #564
            fprintf(f, "dropped %s %.6f %.6f %.6f %d %zu", g.body.c_str(), g.local.x, g.local.y, g.local.z, g.armed ? 1 : 0, g.items.size());
            for (const InvSlot& it : g.items) fprintf(f, " %s %lld", SavedItemToken(it).c_str(), (long long)it.centi);
            fprintf(f, "\n");
            // (#1852) its id (replication matches piles by it), when and by whom it was dropped (others wait 2 s)
            fprintf(f, "dropped_mp %u %lld %s\n", g.id, (long long)g.diedAt, g.owner.empty() ? "-" : g.owner.c_str());
            continue;
        }
        fprintf(f, "grave %s %.6f %.6f %.6f %d %zu", g.body.c_str(), g.local.x, g.local.y, g.local.z, g.offHand, g.items.size());
        for (const InvSlot& it : g.items) fprintf(f, " %s %lld", SavedItemToken(it).c_str(), (long long)it.centi);
        fprintf(f, " %s\n", g.name.c_str()); // last: the name has a space in it
        // (#804) whose, when, the stone: a line of its own after the grave's (older saves lack it: anyone's, now)
        fprintf(f, "grave_mp %u %lld %lld %d %s\n", g.id, (long long)g.diedAt, (long long)g.ownerSeen, (int)g.style, g.owner.empty() ? "-" : g.owner.c_str());
    }
}

void Combat_LoadDone(int64_t savedAt) {
    const int64_t now = WallNow();
    if (savedAt <= 0 || savedAt >= now) return;
    for (Grave& g : graves)
        if (!g.dropped && !g.owner.empty()) g.ownerSeen = std::min(g.ownerSeen, savedAt) + (now - savedAt);
}

bool Combat_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "grave_counter") == 0) { if (fscanf(f, " %d", &graveCounter) != 1) graveCounter = 0; return true; }
    if (strcmp(tok, "grave_mp") == 0) { // (#804) for the grave just read
        unsigned id = 0; long long died = 0, seen = 0; int style = 0; char owner[64] = {};
        if (fscanf(f, " %u %lld %lld %d %63[^\n]", &id, &died, &seen, &style, owner) == 5 && lastLoaded == LoadedLast::Grave && !graves.empty()) { // (#1856 M19: not a grave left out's line on the one before)
            TrimRight(owner); // (#3465) the rest of the line: an owner may hold spaces
            Grave& g = graves.back();
            g.id = id; g.diedAt = died; g.ownerSeen = seen; g.style = (uint8_t)(style % 3);
            g.owner = strcmp(owner, "-") == 0 ? std::string() : std::string(owner);
        }
        lastLoaded = LoadedLast::None;
        ++graveVersion;
        return true;
    }
    if (strcmp(tok, "dropped_mp") == 0) { // (#1852) for the pile just read (none: it was empty and left out)
        unsigned id = 0; long long died = 0; char owner[64] = {};
        if (fscanf(f, " %u %lld %63[^\n]", &id, &died, owner) == 3 && lastLoaded == LoadedLast::Pile && !graves.empty()) {
            TrimRight(owner); // (#3465) the rest of the line: an owner may hold spaces
            Grave& g = graves.back();
            g.id = id; g.diedAt = died;
            g.owner = strcmp(owner, "-") == 0 ? std::string() : std::string(owner);
            dropCounter = std::max(dropCounter, id & 0x7fffffffu); // new piles number past it
        }
        lastLoaded = LoadedLast::None;
        ++graveVersion;
        return true;
    }
    if (strcmp(tok, "grave_fresh") == 0) { // (#3802) for the grave or pile that follows
        loadedFresh.clear();
        size_t n = 0, i = 0; long long ticks = 0;
        if (fscanf(f, " %zu", &n) == 1) for (size_t k = 0; k < n && fscanf(f, " %zu %lld", &i, &ticks) == 2; ++k) loadedFresh.push_back({ i, ticks });
        return true;
    }
    const bool dropped = strcmp(tok, "dropped") == 0;
    if (strcmp(tok, "grave") != 0 && !dropped) return false;
    std::vector<std::pair<size_t, int64_t>> fresh;
    fresh.swap(loadedFresh);
    lastLoaded = LoadedLast::None;
    Grave g;
    char body[64] = {};
    size_t n = 0;
    int flag = -1; // a grave's off-hand index, a dropped pile's armed
    if (fscanf(f, " %63s %lf %lf %lf %d %zu", body, &g.local.x, &g.local.y, &g.local.z, &flag, &n) != 6) return true;
    if (dropped) { g.dropped = true; g.armed = flag != 0; } else g.offHand = flag;
    g.body = body;
    const int savedOff = g.offHand;
    g.offHand = -1; // (#1856 M18) set below to where the off hand's item lands: an item left out before it shifts the rest
    for (size_t i = 0; i < n; ++i) {
        char tok[512] = {};
        long long c = 0;
        if (fscanf(f, " %511s %lld", tok, &c) != 2) return true;
        char id[64] = {};
        std::string data; // (#1730) "id|record"
        if (const char* bar = strchr(tok, '|')) { snprintf(id, sizeof id, "%.*s", (int)(bar - tok), tok); data = bar + 1; if (!ItemData::Valid(data)) data.clear(); }
        else snprintf(id, sizeof id, "%.63s", tok); // (#1815) bounded: -O1's -Wformat-truncation rejected "%s" of a 512-byte token
        if (const char* now = RetiredItem(id); *now) snprintf(id, sizeof id, "%s", now); // #1090
        if (!itemDB.find(id) || c <= 0) continue;
        if ((int)i == savedOff) g.offHand = (int)g.items.size();
        {
            InvSlot s{ id, std::min<int64_t>(c, Inventory::kMaxSavedCenti) }; s.data = data; // (#3552)
            for (const auto& [at, ticks] : fresh) {
                if (at == i) s.freshLeft = ticks;
            }
            g.items.push_back(s);
        }
    }
    if (!dropped) { // a pile has no name
        char name[64] = {};
        if (fscanf(f, " %63[^\n]", name) != 1) return true;
        g.name = name;
    }
    if (g.offHand >= (int)g.items.size()) g.offHand = -1;
    if (!dropped) { // (#804) an older save's grave: an id of its own and a stone (a grave_mp line, when there is one, sets both)
        g.id = 0x80000000u + (uint32_t)graves.size();
        g.style = Combat_GraveStyle(g.body, g.local, g.id);
        g.diedAt = g.ownerSeen = WallNow();
    } else { // (#1852) an id of its own (an older save has no dropped_mp line; one that follows sets it), anyone's now
        g.id = 0x80000000u | ++dropCounter;
        g.diedAt = WallNow();
    }
    if (!g.items.empty()) { graves.push_back(std::move(g)); ++graveVersion; lastLoaded = dropped ? LoadedLast::Pile : LoadedLast::Grave; }
    return true;
}

// --test-combat: knockback, the shield block (front, behind, guard break, stamina and its regen delay), no block
// without a shield, and a killing hit, on the local player at the spawn, in sim time.
bool Combat_TestFrame(Scene& world) {
    PlayerSession& s = LocalSession();
    SurvivalState& sv = s.survival;
    Player& p = s.player;
    InvSlot& off = s.inventory.grid()[Inventory::kOffHand];
    static int step = 0;
    static double t0 = 0.0;
    static bool ok = true;
    static DVec3 local0{};
    static float pushPlain = 0.0f;
    static int savedDifficulty = 1;
    const double now = SimTime();
    auto check = [&](bool c, const char* what) { ok &= c; printf("bench: combat: %s: %s\n", what, c ? "yes" : "NO"); };
    auto local = [&]() { return p.nearest ? p.nearest->toLocalD(p.position) : p.position; };
    // A source 2 m away along the level view (sign +1: in front, -1: behind), world space.
    auto sourceAt = [&](float sign) {
        const Vector3 f = Vector3Normalize(Vector3Subtract(p.forward, Vector3Scale(p.up, Vector3DotProduct(p.forward, p.up))));
        return p.position + Vector3Scale(f, 2.0f * sign);
    };
    auto hit = [&](float amount, float sign, float knock) {
        DamageEvent e;
        e.amount = amount; e.hasSource = true; e.source = sourceAt(sign); e.knockback = knock;
        return Combat_Damage(s, e);
    };
    // A fixed sideways direction at a body-local point, and the direction of a point `dist` m along it (spawnOn takes one).
    auto sideOf = [](Vector3 up) {
        Vector3 side = Vector3CrossProduct(up, Vector3{ 0, 1, 0 });
        if (Vector3LengthSqr(side) < 1e-6f) side = Vector3CrossProduct(up, Vector3{ 1, 0, 0 });
        return Vector3Normalize(side);
    };
    auto standOff = [&](const DVec3& l, float dist) {
        const Vector3 up = Vector3Normalize(Vector3{ (float)l.x, (float)l.y, (float)l.z });
        return Vector3Normalize(Vector3Add(Vector3Scale(up, (float)l.length()), Vector3Scale(sideOf(up), dist)));
    };
    auto finish = [&]() {
        off = InvSlot{};
        testHoldBlock = false;
        printf("bench: combat: %s\n", ok ? "PASS" : "FAIL");
        step = 99;
        return true;
    };
    switch (step) {
    case 0: // benches start in the free-fly camera: out of it, standing at the spawn, bare hands, full bars
        if (t0 == 0.0) {
            t0 = now;
            Planetoid* start = world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get());
            const auto* pf = start ? dynamic_cast<const PlanetField*>(start->field.get()) : nullptr;
            if (!start || !pf) { printf("bench: combat: no planet\n"); ok = false; return finish(); }
            p.flyMode = false;
            p.spawnOn(world, *start, start->dirToWorld(pf->findSpawnDir(start->seed)));
            s.inventory.grid()[Inventory::kGrid + s.hotbar.selected] = InvSlot{};
            return false;
        }
        if (!p.grounded || !p.nearest) {
            if (now - t0 < 20.0) return false;
            printf("bench: combat: the player never stood on the ground (grounded %d, body %s, fly %d)\n", p.grounded, p.nearest ? "yes" : "none", p.flyMode);
            ok = false;
            return finish();
        }
        sv.health = sv.stamina = 100.0f;
        local0 = local();
        {
            const DamageResult r = hit(10.0f, 1.0f, 6.0f);
            check(std::fabs(r.dealt - 10.0f) < 1e-3f && !r.blocked && std::fabs(sv.health - 90.0f) < 1e-3f, "an unblocked hit takes its damage");
            check(Combat_HitStop(s, false) && !Combat_HitStop(s, true), "a hit-stop follows the hit (none with Reduce motion)");
        }
        t0 = now; step = 1;
        return false;
    case 1: // the push: away from the source
        if (now - t0 < 0.6) return false;
        pushPlain = (float)(local() - local0).length();
        printf("bench: combat: knocked back %.2f m\n", pushPlain);
        check(pushPlain > 1.0f, "knockback pushes the player away");
        // RMB held with bare hands and no shield: no block.
        testHoldBlock = true;
        t0 = now; step = 2;
        return false;
    case 2:
        if (now - t0 < 0.1) return false;
        check(!sv.blocking && !s.terrainTool.rmbBlocks, "no shield in the off hand: RMB does not block");
        off.id = "wooden_shield"; off.centi = 100;
        t0 = now; step = 3;
        return false;
    case 3: // a shield in the off hand, RMB held, landed again: a hit from in front
        if (now - t0 < 0.6 || (!p.grounded && now - t0 < 3.0)) return false; // (#1218, #1776) held past the parry window: an ordinary block
        check(sv.blocking && s.terrainTool.rmbBlocks, "a shield in the off hand: RMB blocks (and builds nothing)");
        sv.health = sv.stamina = 100.0f;
        local0 = local();
        {
            const DamageResult r = hit(20.0f, 1.0f, 6.0f);
            printf("bench: combat: blocked in front: dealt %.1f, stamina %.1f\n", r.dealt, sv.stamina);
            check(r.blocked && std::fabs(r.dealt - 5.0f) < 1e-3f && std::fabs(sv.stamina - 77.5f) < 1e-3f, "the shield stops three quarters of a hit in front, for 1.5 stamina a point");
        }
        t0 = now; step = 4;
        return false;
    case 4: {
        if (now - t0 < 0.6) return false;
        const float pushBlocked = (float)(local() - local0).length();
        printf("bench: combat: knocked back through a block %.2f m (unblocked %.2f m)\n", pushBlocked, pushPlain);
        check(pushBlocked < 0.7f * pushPlain, "a block takes most of the push");
        const double since = now - sv.staminaUsedAt;
        printf("bench: combat: stamina %.2f s after the block: %.1f\n", since, sv.stamina);
        if (since < DefenseTune::kStaminaRegenDelay) check(std::fabs(sv.stamina - 77.5f) < 0.01f, "no stamina back in the first second");
        else printf("bench: combat: (a slow frame: the first-second check is past, skipped)\n");
        step = 5;
        return false;
    }
    case 5: { // regen 25 a second after the first second (checked against the time that really passed)
        const double since = now - sv.staminaUsedAt;
        if (since < 1.6) return false;
        const float expect = std::min(100.0f, 77.5f + 25.0f * (float)(since - DefenseTune::kStaminaRegenDelay));
        printf("bench: combat: stamina %.2f s after the block: %.1f (expected %.1f)\n", since, sv.stamina, expect);
        check(std::fabs(sv.stamina - expect) < 1.0f, "then 25 stamina a second");
        step = 6;
        return false;
    }
    case 6: { // landed: a hit from behind, a guard break, then a killing hit
        if (!p.grounded && now - t0 < 6.0) return false;
        sv.health = sv.stamina = 100.0f;
        const DamageResult behind = hit(20.0f, -1.0f, 0.0f);
        check(!behind.blocked && std::fabs(behind.dealt - 20.0f) < 1e-3f, "a block does not cover hits from behind");
        sv.health = 100.0f; sv.stamina = 2.0f;
        const DamageResult broken = hit(20.0f, 1.0f, 0.0f);
        check(broken.guardBroken && std::fabs(broken.dealt - 20.0f) < 1e-3f && !sv.blocking, "out of stamina the guard breaks");
        off = InvSlot{};
        testHoldBlock = false;
        savedDifficulty = worldDifficulty;
        worldDifficulty = 1; // the first death: normal, carrying nothing
        sv.blocking = false; sv.health = 5.0f; sv.stamina = 100.0f;
        const DamageResult kill = hit(10.0f, 1.0f, 0.0f);
        check(kill.killed, "a hit past the last health kills");
        t0 = now; step = 7;
        return false;
    }
    case 7: // the survival step turns it into a death (the death above was on normal: nothing carried, nothing lost)
        if (!sv.dead && now - t0 < 1.0) return false;
        check(sv.dead, "the player dies");
        step = 8;
        return false;
    case 8: // respawned: on normal, die carrying an axe, 100 stone and 5 dirt
        if (sv.dead || !p.grounded) return false;
        s.inventory.clear();
        s.toolWear.used.clear();
        s.inventory.add("stone_axe", 1); s.inventory.add("stone", 100); s.inventory.add("dirt", 5);
        sv.health = 1.0f;
        hit(10.0f, 1.0f, 0.0f);
        t0 = now; step = 9;
        return false;
    case 9: {
        if (!sv.dead && now - t0 < 1.0) return false;
        const int wear = s.toolWear.used.count("stone_axe") ? s.toolWear.used["stone_axe"] : 0;
        printf("bench: combat: normal death: stone %d, dirt %d, axe wear %d of %d\n", s.inventory.count("stone"), s.inventory.count("dirt"), wear, ToolDurability(ToolOf("stone_axe")));
        check(sv.dead && s.inventory.count("stone") == 90 && s.inventory.count("dirt") == 5 && s.inventory.count("stone_axe") == 1 && wear == ToolDurability(ToolOf("stone_axe")) / 10,
              "normal: a tenth of the total carried of each resource kind (rounded down) and a tenth of tool life");
        step = 10;
        return false;
    }
    case 10: // respawned: walk 20 m off (the grave must lie out of reach of the respawn)
        if (sv.dead || !p.grounded || !p.nearest) return false;
        {
            const DVec3 l = p.nearest->toLocalD(p.position);
            p.spawnOn(world, *p.nearest, p.nearest->dirToWorld(standOff(l, 20.0f)));
        }
        t0 = now; step = 100;
        return false;
    case 100: // on hard, die carrying the axe, the stone and a shield in the off hand
        if ((!p.grounded && now - t0 < 5.0) || now - t0 < 0.5) return false;
        worldDifficulty = 2;
        off.id = "wooden_shield"; off.centi = 100;
        sv.health = 1.0f;
        hit(10.0f, 1.0f, 0.0f);
        t0 = now; step = 11;
        return false;
    case 11: {
        if (!sv.dead && now - t0 < 1.0) return false;
        int held = 0;
        for (const InvSlot& c : s.inventory.grid()) if (!c.empty()) ++held;
        check(sv.dead && held == 0 && graves.size() == 1 && graves[0].items.size() == 4, "hard: everything goes into one grave");
        // The grave survives a save and a load.
        FILE* f = fopen("bench_grave.tmp", "w+"); // (tmpfile() fails on Windows without rights to the drive root)
        check(f != nullptr, "a scratch file for the grave save");
        if (f) {
            Combat_Save(f);
            const Grave before = graves[0];
            graves.clear();
            rewind(f);
            char tok[64];
            while (fscanf(f, " %63s", tok) == 1) if (!Combat_LoadLine(tok, f)) break;
            fclose(f);
            remove("bench_grave.tmp");
            const bool same = graves.size() == 1 && graves[0].name == before.name && graves[0].items.size() == before.items.size() &&
                              graves[0].offHand == before.offHand && (graves[0].local - before.local).length() < 1e-3;
            check(same, "the grave saves and loads");
            // (#804) the loot rule: the owner (and team) at once; others after 15 minutes, never inside the owner's team claim
            const int64_t t = 1795000000;
            check(Combat_CanLoot("ann", t, "ann", t, false), "the owner loots at once");
            check(!Combat_CanLoot("ann", t, "bob", t + 60, false), "another player can't within 15 minutes");
            check(Combat_CanLoot("ann", t, "bob", t + kGraveOpenToAllSeconds, false), "and can after 15 minutes");
            check(!Combat_CanLoot("ann", t, "bob", t + 3600, true), "but never inside the owner's team claim");
            check(Combat_CanLoot("", t, "bob", t, false), "single player's graves: anyone");
            gSameTeam = [](const std::string& a, const std::string& b) { return (a == "ann" && b == "cat") || (a == "cat" && b == "ann"); };
            check(Combat_CanLoot("ann", t, "cat", t, false), "a teammate loots at once");
            gSameTeam = nullptr;
            int styles[3] = { 0, 0, 0 };
            for (uint32_t i = 1; i <= 30; ++i) ++styles[Combat_GraveStyle("terra", DVec3{ i * 3.0, 60000.0, -i * 2.0 }, i) % 3];
            check(styles[0] > 0 && styles[1] > 0 && styles[2] > 0 && Combat_GraveStyle("terra", DVec3{ 3.0, 60000.0, -2.0 }, 1) == Combat_GraveStyle("terra", DVec3{ 3.0, 60000.0, -2.0 }, 1),
                  "graves pick all three stones, the same one for the same grave");
        }
        step = 12;
        return false;
    }
    case 12: // respawned: walk up to the grave (stand on it) and take it all back
        if (sv.dead || !p.grounded || graves.empty()) {
            if (graves.empty() && !sv.dead) step = 13; // the respawn was next to it already
            return false;
        }
        {
            // First stand 4 m off and look at the cairn (bench_grave.png), then step onto it.
            Planetoid* b = p.nearest;
            const DVec3 l = graves[0].local;
            if (b && b->name == graves[0].body) {
                p.spawnOn(world, *b, b->dirToWorld(standOff(l, 4.0f)));
                const Vector3 up = Vector3Normalize(Vector3{ (float)l.x, (float)l.y, (float)l.z });
                p.forward = b->dirToWorld(Vector3Normalize(Vector3Subtract(Vector3Scale(sideOf(up), -1.0f), Vector3Scale(up, 0.35f)))); // toward it, a little down
            }
        }
        t0 = now; step = 120;
        return false;
    case 120:
        if (now - t0 < 2.0) return false;
        TakeScreenshot("bench_grave.png");
        {
            Planetoid* b = p.nearest;
            const DVec3 l = graves.empty() ? DVec3{} : graves[0].local;
            if (b && !graves.empty() && b->name == graves[0].body) p.spawnOn(world, *b, b->dirToWorld(Vector3Normalize(Vector3{ (float)l.x, (float)l.y, (float)l.z })));
        }
        t0 = now; step = 13;
        return false;
    case 13:
        if (!graves.empty() && now - t0 < 5.0) return false;
        printf("bench: combat: after the grave: axe %d, stone %d, dirt %d, off hand %s\n", s.inventory.count("stone_axe"), s.inventory.count("stone"),
               s.inventory.count("dirt"), off.empty() ? "empty" : off.id.c_str());
        check(graves.empty() && s.inventory.count("stone_axe") == 1 && s.inventory.count("stone") == 90 && s.inventory.count("dirt") == 5 && off.id == "wooden_shield",
              "walking up to the grave takes everything back, the shield to the off hand");
        worldDifficulty = savedDifficulty;
        return finish();
    default:
        return true;
    }
}


#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#828): a grave's map label ----
#include "unit_helpers.h"

namespace {
std::vector<GraveInfo> Piles() { std::vector<GraveInfo> o; for (const GraveInfo& g : Combat_GraveList()) if (g.dropped) o.push_back(g); return o; }
std::vector<GraveInfo> SaveAndLoad(const std::string& extra = "") { // the save's grave lines (plus extra), read back after a reset
    FILE* f = UnitTest::ScratchFile();
    if (!f) { ADD_FAILURE() << "no scratch file (the temp dir is unwritable)"; return {}; }
    Combat_Save(f);
    fputs(extra.c_str(), f);
    rewind(f);
    Combat_Reset();
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) Combat_LoadLine(tok, f);
    fclose(f);
    return Piles();
}
}

// (#3802) Dropping food and picking it up again does not refresh it, a save in between included.
TEST(Combat, DroppedFoodKeepsItsFreshness) {
    UnitTest::EnsureItemDB();
    Combat_Reset();
    InvSlot berries{ "berries", 300 };
    berries.freshLeft = 4000;
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 0 }, InvSlot{ "stone", 100 }, "alice-uuid"));
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 0 }, berries, "alice-uuid"));
    berries.centi = 100; berries.freshLeft = 8000;
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 0 }, berries, "alice-uuid")); // merged by amount: 5000
    SaveAndLoad();
    Inventory inv;
    Combat_PickUpGravesFor("terra", { 0, 60000, 100 }, inv, "alice-uuid", false, false); // walked away: the pile arms
    ASSERT_TRUE(Combat_PickUpGravesFor("terra", { 0, 60000, 0 }, inv, "alice-uuid", false, false));
    int64_t got = -1;
    for (const InvSlot& s : inv.grid()) if (s.id == "berries") got = s.freshLeft;
    EXPECT_EQ(got, 5000);
    Combat_Reset();
}

// (#3802) A grave stays frozen: food taken out ages again from the stored amount, neither reset to
// fresh nor charged for the time spent in the grave (a save in between included).
TEST(Combat, GraveFoodKeepsAgeingFromWhereItStopped3802) {
    UnitTest::EnsureItemDB();
    int (*saved)(const std::string&) = gFoodShelfDays;
    gFoodShelfDays = [](const std::string& id) { return id == "berries" ? 2 : 0; };
    Combat_Reset();
    SaveAndLoad("grave_fresh 1 0 5000\ngrave terra 0 60000 0 -1 1 berries 300 Grave 1\ngrave_mp 1 100 100 0 alice-uuid\n");
    SaveAndLoad(); // a save in between: the grave stays frozen, no ticks are charged
    Inventory inv;
    ASSERT_TRUE(Combat_PickUpGravesFor("terra", { 0, 60000, 0 }, inv, "alice-uuid", false, false));
    EXPECT_EQ(inv.freshOf("berries"), 5000) << "not reset to 2 days fresh, not charged for the grave";
    inv.spoil(1000);
    EXPECT_EQ(inv.freshOf("berries"), 4000) << "ages again from where it stopped";
    inv.spoil(4000);
    EXPECT_DOUBLE_EQ(inv.amount("rot"), 3.0);
    EXPECT_EQ(inv.freshOf("berries"), -1);
    gFoodShelfDays = saved;
    Combat_Reset();
}

// (#3802) Food in a dropped pile ages and rots; food in a grave does not.
TEST(Combat, DroppedPilesAgeAndGravesDoNot) {
    UnitTest::EnsureItemDB();
    Combat_Reset();
    SaveAndLoad("grave_fresh 1 0 100\n"
                "grave terra 0 60000 0 -1 1 berries 100 Grave 1\n");
    InvSlot berries{ "berries", 100 };
    berries.freshLeft = 100;
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 20 }, berries, "alice-uuid"));
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 40 }, InvSlot{ "berries", 100 }, "alice-uuid")); // untracked
    const uint32_t before = Combat_GraveVersion();
    Combat_SpoilPiles(40);
    EXPECT_EQ(Combat_GraveVersion(), before) << "nothing rotted yet";
    Combat_SpoilPiles(60);
    EXPECT_NE(Combat_GraveVersion(), before) << "a rotted pile is resent";
    auto take = [](double z) {
        Inventory inv;
        Combat_PickUpGravesFor("terra", { 0, 60000, z + 100 }, inv, "alice-uuid", false, false); // walked away: a pile arms
        Combat_PickUpGravesFor("terra", { 0, 60000, z }, inv, "alice-uuid", false, false);
        for (const InvSlot& s : inv.grid()) if (!s.empty()) return std::make_pair(s.id, s.freshLeft);
        return std::make_pair(std::string(), int64_t(-1));
    };
    EXPECT_EQ(take(20).first, "rot");
    const int64_t shelf = gFoodShelfDays("berries") * Inventory::kTicksPerDay;
    EXPECT_EQ(take(40), std::make_pair(std::string("berries"), shelf - 100));
    EXPECT_EQ(take(0), std::make_pair(std::string("berries"), int64_t(100))) << "a grave stays frozen";
    Combat_Reset();
}

// (#5637) A dropped pile keeps what the pickup filter leaves; the rest of it comes along.
TEST(Combat, APileKeepsWhatThePickupFilterLeaves) {
    UnitTest::EnsureItemDB();
    Combat_Reset();
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 0 }, InvSlot{ "stone", 1000 }, "alice-uuid"));
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 0 }, InvSlot{ "iron_ore", 300 }, "alice-uuid"));
    Inventory inv;
    inv.pickup.keep("stone", 4);
    Combat_PickUpGravesFor("terra", { 0, 60000, 100 }, inv, "alice-uuid", false, false); // walked away: the pile arms
    ASSERT_TRUE(Combat_PickUpGravesFor("terra", { 0, 60000, 0 }, inv, "alice-uuid", false, false));
    EXPECT_DOUBLE_EQ(inv.amount("stone"), 4.0);
    EXPECT_DOUBLE_EQ(inv.amount("iron_ore"), 3.0);
    ASSERT_EQ(Piles().size(), 1u);
    inv.pickup.collect("stone");
    Combat_PickUpGravesFor("terra", { 0, 60000, 100 }, inv, "alice-uuid", false, false);
    ASSERT_TRUE(Combat_PickUpGravesFor("terra", { 0, 60000, 0 }, inv, "alice-uuid", false, false));
    EXPECT_DOUBLE_EQ(inv.amount("stone"), 10.0);
    EXPECT_TRUE(Piles().empty());
    Combat_Reset();
}

// (#1852) Dropped piles keep their ids, owners and times over a save; an older save's piles (no dropped_mp line) get ids of
// their own; and a pile dropped after a load never takes a loaded one's id.
TEST(Combat, DroppedPilesKeepIdsAndOwnersOverASave) {
    UnitTest::EnsureItemDB();
    Combat_Reset();
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 0 }, InvSlot{ "stone", 300 }, "alice-uuid"));
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 20 }, InvSlot{ "stone", 200 }, "bob-uuid"));
    const std::vector<GraveInfo> before = Piles();
    ASSERT_EQ(before.size(), 2u);
    const std::vector<GraveInfo> after = SaveAndLoad();
    ASSERT_EQ(after.size(), 2u);
    for (size_t k = 0; k < 2; ++k) {
        EXPECT_EQ(after[k].id, before[k].id);
        EXPECT_EQ(after[k].owner, before[k].owner);
        EXPECT_EQ(after[k].diedAt, before[k].diedAt);
    }
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 40 }, InvSlot{ "stone", 100 }, "alice-uuid"));
    const std::vector<GraveInfo> three = Piles();
    ASSERT_EQ(three.size(), 3u);
    EXPECT_NE(three[2].id, three[0].id);
    EXPECT_NE(three[2].id, three[1].id);
    // An older save: two piles, no dropped_mp lines.
    Combat_Reset();
    const std::vector<GraveInfo> old = SaveAndLoad("dropped terra 0 60000 0 1 1 stone 100\ndropped terra 0 60000 9 1 1 stone 100\n");
    ASSERT_EQ(old.size(), 2u);
    EXPECT_NE(old[0].id, 0u);
    EXPECT_NE(old[0].id, old[1].id);
    Combat_Reset();
}

// (#3552) A grave's count near 2^63 is clamped like a slot's: the off hand takes it as it is.
TEST(Combat, GraveCountAtTheIntLimitIsClamped) {
    UnitTest::EnsureItemDB();
    Combat_Reset();
    SaveAndLoad("grave terra 0 60000 0 0 1 wooden_shield 9223372036854775807 Grave 1\n");
    Inventory inv;
    ASSERT_TRUE(Combat_PickUpGravesFor("terra", { 0, 60000, 0 }, inv, "alice-uuid", false, false));
    EXPECT_EQ(inv.offHand().centi, Inventory::kMaxSavedCenti);
    Combat_Reset();
}

// (#1856 M18, M19) Loading graves: an unknown item before the off hand's leaves the off hand on its own item; a grave left
// out (nothing it held is known) takes its grave_mp line with it, not onto the grave before.
TEST(Combat, GraveLoadKeepsOffHandAndOwnLines) {
    UnitTest::EnsureItemDB();
    Combat_Reset();
    SaveAndLoad("grave terra 0 60000 0 1 2 no_such_item 100 wooden_shield 100 Grave 1\n"
                "grave_mp 1 100 100 0 alice-uuid\n"
                "grave terra 0 60000 9 -1 1 no_such_item 100 Grave 2\n"
                "grave_mp 2 200 200 0 bob-uuid\n");
    const std::vector<GraveInfo> all = Combat_GraveList();
    ASSERT_EQ(all.size(), 1u);
    EXPECT_EQ(Combat_TestGraveOffHand(0), 0);   // the shield, now the only item
    EXPECT_EQ(all[0].owner, "alice-uuid");      // not bob's (the grave left out)
    EXPECT_EQ(all[0].id, 1u);
    Combat_Reset();
}

// A multiplayer grave reads its time until it opens to others (15 min after the death), then "open to all"; a single
// player's grave (no owner: anyone may take it) its name alone; a waypoint that is no grave is not one.
TEST(Combat, AGraveOnTheMapSaysWhenItOpensToOthers) {
    Combat_Reset();
    const int64_t now = (int64_t)time(nullptr);
    std::vector<GraveInfo> list(3);
    list[0].id = 1; list[0].body = "terra"; list[0].local = { 0, 60000, 0 }; list[0].owner = "bob-uuid"; list[0].name = "bob's grave 1"; list[0].diedAt = now - 60;
    list[1].id = 2; list[1].body = "terra"; list[1].local = { 0, 60000, 10 }; list[1].owner = "bob-uuid"; list[1].name = "bob's grave 2"; list[1].diedAt = now - 20 * 60;
    list[2].id = 3; list[2].body = "terra"; list[2].local = { 0, 60000, 20 }; list[2].name = "Grave 3"; list[2].diedAt = now;
    Combat_SetGraveMirror(list, "someone-else");
    std::string label;
    ASSERT_TRUE(Combat_GraveMark("terra", "bob's grave 1", label));
    EXPECT_EQ(label, "bob's grave 1, open to all in 14 min");
    ASSERT_TRUE(Combat_GraveMark("terra", "bob's grave 2", label));
    EXPECT_EQ(label, "bob's grave 2, open to all");
    ASSERT_TRUE(Combat_GraveMark("terra", "Grave 3", label));
    EXPECT_EQ(label, "Grave 3");
    EXPECT_FALSE(Combat_GraveMark("terra", "Copper hill", label)) << "a plain waypoint";
    EXPECT_FALSE(Combat_GraveMark("luna", "Grave 3", label)) << "on another body";
    Combat_Reset();
}

TEST(Combat, ArmourReducesAHit) {
    ASSERT_TRUE(Armour_Load());
    SurvivalState sv;
    Player p;
    Armour_Dress(sv.worn, "bronze");
    Combat_RefreshArmour(sv, 0.0f);
    DamageEvent e; e.amount = 10.0f; e.type = DamageType::Slash; e.kind = DamageKind::Melee;
    const DamageResult r = Combat_DamageFor(sv, p, e);
    EXPECT_NEAR(r.dealt, 10.0f * (1.0f - 0.45f) - 2.0f, 0.05f);
}

// (#3368) The added part goes through its own type's resistances and lands on top of the primary's.
TEST(Combat, SecondComponentIsSummedIntoDealt) {
    ASSERT_TRUE(Armour_Load());
    SurvivalState sv;
    Player p;
    Armour_Dress(sv.worn, "bronze");
    Combat_RefreshArmour(sv, 0.0f);
    DamageEvent e; e.amount = 10.0f; e.type = DamageType::Slash; e.kind = DamageKind::Melee;
    e.extraAmount = 4.0f; e.extraType = DamageType::Heat;
    const DamageResult r = Combat_DamageFor(sv, p, e);
    const float rs = 10.0f * (1.0f - sv.resist.r[(int)DamageType::Slash]) + 4.0f * (1.0f - sv.resist.r[(int)DamageType::Heat]);
    const float expect = std::max(14.0f * 0.1f, rs - sv.resist.armour);
    EXPECT_NEAR(r.dealt, expect, 0.01f);
    EXPECT_NEAR(sv.hitDamageTaken, expect, 0.01f);
    DamageEvent plain; plain.amount = 10.0f; plain.type = DamageType::Slash; plain.kind = DamageKind::Melee;
    EXPECT_NEAR(Combat_DamageFor(sv, p, plain).dealt, Damage_Apply(10.0f, DamageType::Slash, sv.resist), 0.01f);
}

// (#3685) A remote's parryable hit is held for its round trip, capped, and judged then.
TEST(Combat, ParryHoldIsTheRoundTripCapped) {
    EXPECT_FLOAT_EQ(Combat_ParryHoldSec(-1), 0.0f) << "unknown ping";
    EXPECT_FLOAT_EQ(Combat_ParryHoldSec(0), 0.0f);
    EXPECT_NEAR(Combat_ParryHoldSec(100), 0.1f, 1e-6f);
    EXPECT_FLOAT_EQ(Combat_ParryHoldSec(1000), kParryLatencyCapSec) << "the cap binds";
    EXPECT_FLOAT_EQ(kParryLatencyCapSec, 0.15f);
}

// (#3685) Strike at 10 s, window 0.2 s, live span 0.15 s, round trip 0.1 s: the press is judged against 10.1 s.
TEST(Combat, ParryJudgedWhenTheDefenderSawTheStrike) {
    const double strike = 10.0, seen = strike + Combat_ParryHoldSec(100);
    EXPECT_TRUE(Combat_ParryOverlaps(10.08, 0.2, seen, 0.15)) << "late on the host, on time for the defender";
    EXPECT_FALSE(Combat_ParryOverlaps(10.08, 0.2, strike, 0.15));
    EXPECT_FALSE(Combat_ParryOverlaps(9.7, 0.2, seen, 0.15)) << "very early: the window closed before the defender saw the blow";
    EXPECT_TRUE(Combat_ParryOverlaps(9.76, 0.2, seen, 0.15)) << "the earliest press that still reaches it";
    EXPECT_FALSE(Combat_ParryOverlaps(10.2, 0.2, strike + Combat_ParryHoldSec(1000), 0.15)) << "past the cap";
    EXPECT_TRUE(Combat_ParryOverlaps(10.14, 0.2, strike + Combat_ParryHoldSec(1000), 0.15));
}

// (#3685) The same through the hit itself, for a melee blow and a projectile.
TEST(Combat, HeldMeleeAndProjectileParry) {
    if (!Combat4_On()) return; // the parry branch needs the combat-4 rules
    for (DamageKind kind : { DamageKind::Melee, DamageKind::Projectile }) {
        SurvivalState sv; Player p;
        p.position = DVec3{ 0, 0, 0 }; p.up = Vector3{ 0, 1, 0 }; p.forward = Vector3{ 0, 0, 1 };
        DamageEvent e; e.amount = 10.0f; e.kind = kind; e.hasSource = true; e.source = DVec3{ 0, 0, 5 };
        const double seen = SimTime(), strike = seen - 0.1; // held 100 ms
        sv.shieldParryWindow = 0.2f;
        sv.parryStartedAt = strike + 0.05; // pressed after the strike on the host
        EXPECT_TRUE(Combat_DamageFor(sv, p, e, nullptr, seen).parried);
        EXPECT_DOUBLE_EQ(sv.riposteParryAt, seen) << "(#3362) the Riposte window starts when the parry is judged";
        sv.parryLanded = false; sv.parryStartedAt = strike - 0.3; // open at the strike, closed before the defender saw it
        EXPECT_FALSE(Combat_DamageFor(sv, p, e, nullptr, seen).parried);
    }
}

// (#3475) A block against a two-part hit stops and costs stamina on the whole damage, added part included.
TEST(Combat, BlockedTwoPartHitCostsWholeDamage) {
    ASSERT_TRUE(Armour_Load());
    SurvivalState sv;
    Player p;
    sv.blocking = true;
    sv.stamina = 100.0f;
    sv.staminaScale = 1.0f;
    p.position = DVec3{ 0, 0, 0 };
    p.up = Vector3{ 0, 1, 0 };
    p.forward = Vector3{ 0, 0, 1 };
    DamageEvent e; e.amount = 10.0f; e.type = DamageType::Slash; e.kind = DamageKind::Melee;
    e.extraAmount = 4.0f; e.extraType = DamageType::Heat; e.parryable = false;
    e.hasSource = true; e.source = DVec3{ 0, 0, 5 }; // the source is in front of the player, so the block faces it
    const float share = Combat4_On() ? sv.shieldStops : kShieldBlockFraction;
    const DamageResult r = Combat_DamageFor(sv, p, e);
    EXPECT_TRUE(r.blocked);
    EXPECT_NEAR(sv.stamina, 100.0f - 14.0f * share * kBlockCostPerDamage * sv.staminaScale, 1e-3f);
    EXPECT_NEAR(r.dealt, Damage_ApplyEvent(10.0f * (1.0f - share), DamageType::Slash, 4.0f * (1.0f - share), DamageType::Heat, sv.resist), 1e-3f);
}

// (#3356) A 25% chance rolls about a quarter of the time; a crit event says so.
TEST(Combat, CritChanceRolls) {
    const CritStats c{ 0.25f, 0.0f };
    uint32_t state = 1;
    int crits = 0;
    for (int i = 0; i < 4000; ++i) {
        DamageEvent e; e.amount = 10.0f;
        if (Crit_Roll(e, c, state)) { ++crits; EXPECT_TRUE(e.crit); }
    }
    EXPECT_NEAR(crits, 1000, 100);
}

// (#3356) A crit scales both components: x1.5 base plus the bonus; bonus 0 gives x1.5.
TEST(Combat, CritScalesBothComponents) {
    uint32_t state = 1;
    DamageEvent e; e.amount = 10.0f; e.extraAmount = 4.0f;
    const CritStats c{ 1.0f, 0.5f };
    ASSERT_TRUE(Crit_Roll(e, c, state));
    EXPECT_NEAR(e.amount, 20.0f, 0.001f);
    EXPECT_NEAR(e.extraAmount, 8.0f, 0.001f);
    EXPECT_TRUE(e.crit);
    DamageEvent plain; plain.amount = 10.0f; plain.extraAmount = 4.0f;
    const CritStats noBonus{ 1.0f, 0.0f };
    ASSERT_TRUE(Crit_Roll(plain, noBonus, state));
    EXPECT_NEAR(plain.amount, 15.0f, 0.001f);
    EXPECT_NEAR(plain.extraAmount, 6.0f, 0.001f);
    EXPECT_TRUE(plain.crit);
}

// (#3356) No chance: no roll, no change, and the generator is left alone.
TEST(Combat, CritNoneAtZeroChance) {
    const CritStats c{ 0.0f, 0.0f };
    uint32_t state = 1;
    DamageEvent e; e.amount = 10.0f;
    EXPECT_FALSE(Crit_Roll(e, c, state));
    EXPECT_NEAR(e.amount, 10.0f, 0.001f);
    EXPECT_FALSE(e.crit);
    EXPECT_EQ(state, 1u);
}

// (#3356) The roll is deterministic: equal states give equal flags; Crit_Seed makes the shared generator repeatable.
TEST(Combat, CritIsDeterministic) {
    const CritStats c{ 0.5f, 0.0f };
    uint32_t a = 42, b = 42;
    std::vector<bool> flagsA, flagsB;
    for (int i = 0; i < 200; ++i) {
        DamageEvent ea; ea.amount = 10.0f;
        DamageEvent eb; eb.amount = 10.0f;
        flagsA.push_back(Crit_Roll(ea, c, a));
        flagsB.push_back(Crit_Roll(eb, c, b));
    }
    EXPECT_EQ(flagsA, flagsB);
    std::vector<bool> shared1, shared2;
    for (int pass = 0; pass < 2; ++pass) {
        Crit_Seed(7);
        std::vector<bool> flags;
        for (int i = 0; i < 50; ++i) {
            DamageEvent e; e.amount = 10.0f;
            flags.push_back(Crit_Roll(e, c));
        }
        if (pass == 0) shared1 = flags; else shared2 = flags;
    }
    EXPECT_EQ(shared1, shared2);
}

// (#3473) A joined client's prediction never rolls its own crit: the server rolls it and sends the real hit.
TEST(Combat, CritPredictedNeverRolls) {
    Crit_Seed(7);
    const CritStats c{ 1.0f, 0.5f }; // chance 1.0 = always crit
    for (int i = 0; i < 50; ++i) {
        DamageEvent e; e.amount = 10.0f; e.extraAmount = 4.0f;
        DamageEvent copy = e;
        EXPECT_FALSE(Crit_RollAuthoritative(copy, c, true));
        EXPECT_FALSE(copy.crit);
        EXPECT_EQ(copy.amount, 10.0f);
        EXPECT_EQ(copy.extraAmount, 4.0f);
        DamageEvent copy2 = e;
        EXPECT_TRUE(Crit_RollAuthoritative(copy2, c, false));
        EXPECT_TRUE(copy2.crit);
        EXPECT_GT(copy2.amount, 10.0f);
    }
}

// (#3433) The defence XP one hit pays, in order; nothing when a dodge let it pass.
TEST(Combat, DefenceEvents) {
    SurvivalState sv;
    Player p;
    DamageEvent e; e.amount = 12.0f; // tier 2 -> n 1.8
    DamageResult r; r.parried = true;
    const std::vector<SkillXpEvent> parried = Combat_DefendEvents(sv, e, r);
    ASSERT_EQ(parried.size(), 1u);
    EXPECT_EQ(parried[0].event, "parry");
    EXPECT_NEAR(parried[0].n, 1.8, 1e-9);

    DamageResult b; b.blocked = true; b.dealt = 4.0f;
    sv.resist.armour = 2.0f;
    const std::vector<SkillXpEvent> both = Combat_DefendEvents(sv, e, b);
    ASSERT_EQ(both.size(), 2u);
    EXPECT_EQ(both[0].event, "block");
    EXPECT_NEAR(both[0].n, 1.8, 1e-9);
    EXPECT_EQ(both[1].event, "armour_hit_light");
    EXPECT_NEAR(both[1].n, 1.8, 1e-9);

    DamageEvent small; small.amount = 5.0f; // tier 1 -> n 1.0
    DamageResult light; light.dealt = 5.0f;
    sv.resist.armour = 1.0f;
    const std::vector<SkillXpEvent> armourOnly = Combat_DefendEvents(sv, small, light);
    ASSERT_EQ(armourOnly.size(), 1u);
    EXPECT_EQ(armourOnly[0].event, "armour_hit_light");
    EXPECT_NEAR(armourOnly[0].n, 1.0, 1e-9);
    sv.loadClass = LoadClass::Heavy;
    const std::vector<SkillXpEvent> heavy = Combat_DefendEvents(sv, small, light);
    ASSERT_EQ(heavy.size(), 1u);
    EXPECT_EQ(heavy[0].event, "armour_hit_heavy");
    EXPECT_NEAR(heavy[0].n, 1.0, 1e-9);

    DamageResult dodge; dodge.dodged = true; dodge.dealt = 3.0f;
    EXPECT_TRUE(Combat_DefendEvents(sv, small, dodge).empty());
}

// (#3433) A non-local player's hit re-applies the armour perks the refresh overwrote.
TEST(Combat, DefenceArmourPerks) {
    ASSERT_TRUE(Armour_Load());
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    Player p;
    DamageEvent e; e.amount = 10.0f; e.type = DamageType::Slash; e.kind = DamageKind::Melee; // no source: it lands
    const float base = Armour_StaminaScale(Armour_LoadClassOf(0.0f));
    SurvivalState sv;
    SkillState sk;
    sk.ranks["conditioning"] = 5; // armour_load -0.02 a rank -> x0.9
    const DamageResult r = Combat_DamageFor(sv, p, e, &sk);
    EXPECT_NEAR(sv.staminaScale, base * 0.9f, 1e-4f);
    EXPECT_GT(r.dealt, 0.0f);
    SurvivalState sv2;
    Combat_DamageFor(sv2, p, e); // the 3-arg form: no perks
    EXPECT_NEAR(sv2.staminaScale, base, 1e-4f);
}

TEST(Combat, DefenceBlockStep) {
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState sk;
    sk.ranks["firm_stance"] = 5;
    sk.ranks["parry_timing"] = 3;
    SurvivalState sv;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_FLOAT_EQ(sv.shieldStops, 0.80f);
    EXPECT_NEAR(sv.shieldParryWindow, 0.34287f, 1e-5f);
    EXPECT_FLOAT_EQ(sv.parryStartedAt, 0.0);
    EXPECT_NEAR(sv.parryReadyAt, 0.74287, 1e-5);
    EXPECT_TRUE(sv.parrying);
    EXPECT_FALSE(sv.blocking);

    const double ready = sv.parryReadyAt;
    sv.rmbDownAt = -1.0;
    sv.parryStartedAt = -1e9;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_TRUE(sv.blocking);
    EXPECT_FALSE(sv.parrying);
    EXPECT_DOUBLE_EQ(sv.parryReadyAt, ready);
}

TEST(Combat, ParryMissBlocks) { // a missed tap held on is a plain block for the rest of the hold
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState sk;
    SurvivalState sv;
    const long long saved = gSimTick;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_TRUE(sv.parrying);
    EXPECT_FALSE(sv.blocking); // inside the window: the parry, not the block (#1776)
    gSimTick += 30; // +0.5 s, past the 0.33 s window: nothing parried it
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_TRUE(sv.blocking);
    EXPECT_FALSE(sv.parrying);
    gSimTick = saved;
}

TEST(Combat, ParryRepeatTap) { // each tap within 1 s degrades the window x0.6, floor 0.4; waiting resets
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState sk;
    SurvivalState sv;
    const long long saved = gSimTick;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_EQ(sv.parrySpam, 0);
    EXPECT_NEAR(sv.shieldParryWindow, 0.33f, 1e-5f);
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false); // release
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);  // tap again within 1 s
    EXPECT_EQ(sv.parrySpam, 1);
    EXPECT_NEAR(sv.shieldParryWindow, 0.33f * 0.6f, 1e-5f); // x0.6 (GUESS)
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false);
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);  // third tap
    EXPECT_EQ(sv.parrySpam, 2);
    EXPECT_NEAR(sv.shieldParryWindow, 0.33f * 0.4f, 1e-5f); // 0.6^2 = 0.36 -> the 0.4 floor (GUESS)
    sv.lastParryTapAt = SimTime() - 5.0; // waited it out (seeded in the past, #3657 pattern)
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false);
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_EQ(sv.parrySpam, 0);
    EXPECT_NEAR(sv.shieldParryWindow, 0.33f, 1e-5f);
    gSimTick = saved;
}

TEST(Combat, ParryMissedTapGrace) { // (#3688) a tap whose window closed unparried still blocks for the grace, released or not
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState sk;
    SurvivalState sv;
    const long long saved = gSimTick;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_TRUE(sv.parrying);
    EXPECT_FALSE(sv.blocking);
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false); // released: nothing parried it
    EXPECT_FALSE(sv.blocking); // released inside the window: no block
    gSimTick += 22; // +0.3667 s: past the 0.33 s window, inside the 0.15 s grace
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false);
    EXPECT_TRUE(sv.blocking);
    EXPECT_FALSE(sv.parrying);
    gSimTick += 8; // +0.5 s in all: the grace passed
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false);
    EXPECT_FALSE(sv.blocking);
    gSimTick = saved;
}

TEST(Combat, ParryRepeatTapChain) { // (#3688) taps just under the repeat window apart still parry, with the degraded window
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState sk;
    SurvivalState sv;
    const long long saved = gSimTick;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_TRUE(sv.parrying);
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false);
    gSimTick += 50; // +0.833 s: inside the 1.0 s repeat window, past the recovery
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_EQ(sv.parrySpam, 1);
    EXPECT_TRUE(sv.parrying); // a repeat still opens a window
    EXPECT_NEAR(sv.shieldParryWindow, 0.33f * 0.6f, 1e-5f);
    gSimTick = saved;
}

TEST(Combat, ParryNoWindowNoGrace) { // (#3688) a tap that opened no window (recovery) gets no missed-tap grace
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState sk;
    SurvivalState sv;
    const long long saved = gSimTick;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false);
    gSimTick += 2; // inside the recovery: the next tap opens no window
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_NE(sv.parryStartedAt, sv.rmbDownAt); // this tap opened no window (the first tap's is still running)
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false);
    gSimTick += 22;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, false, SimDt(), false);
    EXPECT_FALSE(sv.blocking);
    gSimTick = saved;
}

TEST(Combat, ParryTowerBlockedOnly) { // the tower's window is 0 (data file): no parry, the hold is a block
    ASSERT_TRUE(Skills_Load("resources/data/skills.txt"));
    SkillState sk;
    SurvivalState sv;
    const long long saved = gSimTick;
    Combat_BlockStepFor(sv, sk, "steel_tower_shield", true, true, SimDt(), false);
    EXPECT_LT(sv.shieldParryWindow, 0.001f);
    EXPECT_FALSE(sv.parrying);
    gSimTick += 30;
    Combat_BlockStepFor(sv, sk, "steel_tower_shield", true, true, SimDt(), false);
    EXPECT_TRUE(sv.blocking);
    gSimTick = saved;
}

TEST(Combat, WalkSpeedFactorStagger) {
    ASSERT_TRUE(Combat1_On());
    ASSERT_TRUE(Combat3_On());
    SurvivalState sv;
    EXPECT_FLOAT_EQ(Combat_WalkSpeedFactor(sv), 1.0f);
    sv.poise.stagger = 0.5f;
    EXPECT_FLOAT_EQ(Combat_WalkSpeedFactor(sv), PoiseTune::kPlayerStaggerSlow);
    sv.status.chill = 1.0f;
    EXPECT_NEAR(Combat_WalkSpeedFactor(sv), 0.7f * PoiseTune::kPlayerStaggerSlow, 1e-6f);
}

TEST(Combat, DefenceMoveStep) {
    SkillState sk;
    Player p;
    p.grounded = true;
    SurvivalState sv;
    sv.stamina = 0.0f;
    PlayerInput in;
    Combat_MoveStepFor(sv, p, sk, "", SimDt(), in);
    EXPECT_NEAR(sv.windedLeft, 1.5f - SimDt(), 1e-5f);
    EXPECT_FLOAT_EQ(p.statusSpeed, 0.7f);

    Player p2;
    p2.grounded = true;
    SurvivalState sv2;
    PlayerInput in2;
    in2.press(Act::Dodge);
    Combat_MoveStepFor(sv2, p2, sk, "", SimDt(), in2);
    EXPECT_FLOAT_EQ(sv2.dodgeInvuln, 0.2f);
    EXPECT_FLOAT_EQ(sv2.stamina, 80.0f);
    EXPECT_FLOAT_EQ(p2.dodgeLeft, 0.45f);
    EXPECT_FLOAT_EQ(p2.dodgeDir.x, 0.0f);
    EXPECT_FLOAT_EQ(p2.dodgeDir.y, 0.0f);
    EXPECT_FLOAT_EQ(p2.dodgeDir.z, -1.0f);
}

TEST(Combat, KeystoneDrawbacks) { // (#3433)
    ASSERT_TRUE(Skills_LoadText(R"(
skill blades "Blades" combat
perk drawback blades 4 1 1 "Drawback" "x"
kind drawback keystone
effect drawback no_block 1
effect drawback no_parry 1
effect drawback no_dodge_roll 1
effect drawback no_sprint 1
)"));
    SkillState sk; sk.ranks["drawback"] = 1;
    ASSERT_TRUE(Skills_Slot(sk, "drawback")); // slotted: all four forbidden
    SurvivalState sv; sv.parryStartedAt = -1e9; Player p; p.grounded = true;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_DOUBLE_EQ(sv.parryReadyAt, 0.0); // no_parry: window never opens
    sv.rmbDownAt = -1.0;
    Combat_BlockStepFor(sv, sk, "wooden_shield", true, true, SimDt(), false);
    EXPECT_FALSE(sv.blocking); // no_block
    PlayerInput in; in.press(Act::Dodge);
    Combat_MoveStepFor(sv, p, sk, "", SimDt(), in);
    EXPECT_FLOAT_EQ(p.dodgeLeft, 0.0f); EXPECT_FLOAT_EQ(sv.stamina, 100.0f); // no_dodge_roll
    Player p2; p2.grounded = true; SurvivalState sv2; PlayerInput in2;
    in2.hold(Act::Sprint); in2.hold(Act::Forward);
    Combat_MoveStepFor(sv2, p2, sk, "", SimDt(), in2);
    EXPECT_FLOAT_EQ(p2.runMultiplier, 1.0f); EXPECT_FLOAT_EQ(sv2.stamina, 100.0f); // no_sprint
}

TEST(Combat, KeystoneParryRefund) { // (#3433)
    ASSERT_TRUE(Skills_LoadText(R"(
skill defence "Defence" combat
perk duellist defence 4 1 1 "Duellist" "x"
kind duellist keystone
effect duellist parry_refund 2.0
)"));
    SkillState sk; sk.ranks["duellist"] = 1;
    ASSERT_TRUE(Skills_Slot(sk, "duellist"));
    Player p;
    DamageEvent e; e.amount = 10.0f; e.kind = DamageKind::Melee; e.hasSource = true; e.source = DVec3(0, 0, 5);
    SurvivalState sv; sv.stamina = 50.0f; sv.parryStartedAt = SimTime();
    ASSERT_TRUE(Combat_DamageFor(sv, p, e, &sk).parried);
    EXPECT_FLOAT_EQ(sv.stamina, 65.0f);
    SurvivalState sv2; sv2.stamina = 95.0f; sv2.parryStartedAt = SimTime();
    Combat_DamageFor(sv2, p, e, &sk);
    EXPECT_FLOAT_EQ(sv2.stamina, 100.0f); // capped at DefenseTune::kStaminaMax
    SkillState sk2; sk2.ranks["duellist"] = 1; // ranks but not slotted: no refund
    SurvivalState sv3; sv3.stamina = 50.0f; sv3.parryStartedAt = SimTime();
    Combat_DamageFor(sv3, p, e, &sk2);
    EXPECT_FLOAT_EQ(sv3.stamina, 50.0f);
}

TEST(Combat, KeystoneBlockCost) { // (#3433)
    ASSERT_TRUE(Skills_LoadText(R"(
skill defence "Defence" combat
perk counterweight defence 4 1 1 "Counterweight" "x"
kind counterweight keystone
effect counterweight block_cost 0.5
)"));
    SkillState sk; sk.ranks["counterweight"] = 1;
    ASSERT_TRUE(Skills_Slot(sk, "counterweight"));
    Player p; DamageEvent e; e.amount = 10.0f; e.kind = DamageKind::Melee; e.hasSource = true; e.source = DVec3(0, 0, 5);
    auto blockCost = [&](const SkillState* s) { SurvivalState sv; sv.stamina = 100.0f; sv.blocking = true; sv.parryStartedAt = -1e9; Combat_DamageFor(sv, p, e, s); return 100.0f - sv.stamina; };
    const float costA = blockCost(nullptr);
    ASSERT_GT(costA, 0.0f);
    EXPECT_NEAR(blockCost(&sk), costA * 1.5f, 1e-3f);
}

TEST(Combat, KeystoneLightStaggerImmune) { // (#3433)
    ASSERT_TRUE(Skills_LoadText(R"(
skill defence "Defence" combat
perk fortress defence 4 1 1 "Living Fortress" "x"
kind fortress keystone
effect fortress light_stagger_immune 1
)"));
    SkillState sk; sk.ranks["fortress"] = 1;
    ASSERT_TRUE(Skills_Slot(sk, "fortress"));
    Player p; DamageEvent e; e.amount = 30.0f; e.poise = 50.0f; e.hasSource = true; e.source = DVec3(0, 0, 5); // poise max 15; 50 breaks it unflagged
    SurvivalState sv1; EXPECT_TRUE(Combat_DamageFor(sv1, p, e).staggered);
    SurvivalState sv2; DamageResult r2 = Combat_DamageFor(sv2, p, e, &sk);
    EXPECT_FALSE(r2.staggered); EXPECT_EQ(sv2.staggers, 0); EXPECT_LT(sv2.poise.value, sv2.poise.max);
    DamageEvent e3 = e; e3.heavy = true; SurvivalState sv3;
    EXPECT_TRUE(Combat_DamageFor(sv3, p, e3, &sk).staggered); // heavy ignores the flag
}

TEST(Combat, KeystoneAllResist) { // (#3433)
    ASSERT_TRUE(Skills_LoadText(R"(
skill defence "Defence" combat
perk sentinel defence 4 1 1 "Sentinel" "x"
kind sentinel keystone
effect sentinel all_resist 0.2
)"));
    SkillState sk; sk.ranks["sentinel"] = 1;
    ASSERT_TRUE(Skills_Slot(sk, "sentinel"));
    const int bl = (int)DamageType::Blunt;
    SurvivalState sv; for (float& x : sv.resist.r) x = 0.5f; Combat_ApplyArmourPerks(sv, sk);
    for (float x : sv.resist.r) EXPECT_NEAR(x, 0.7f, 1e-5f); // all +0.2
    SurvivalState sv2; sv2.resist.r[bl] = ArmourTune::kResistSoftCap; Combat_ApplyArmourPerks(sv2, sk);
    EXPECT_FLOAT_EQ(sv2.resist.r[bl], ArmourTune::kResistCap); // (#3687) 0.75 + 0.2: the perk passes the soft cap
    SurvivalState sv3; for (float& x : sv3.resist.r) x = 1.0f; Combat_ApplyArmourPerks(sv3, sk);
    for (float x : sv3.resist.r) EXPECT_FLOAT_EQ(x, 1.0f); // immune (1.0) stays 1.0
    SurvivalState sv4; sv4.resist.r[bl] = 0.9f; Combat_ApplyArmourPerks(sv4, sk);
    EXPECT_FLOAT_EQ(sv4.resist.r[bl], ArmourTune::kResistCap); // 0.9 + 0.2: held at the hard cap
}

TEST(Combat, MobilityStats) { // (#3433) jump_speed, sprint_speed, dodge_distance, dodge_stamina
    ASSERT_TRUE(Skills_LoadText(R"(
skill blades "Blades" combat
perk mobility blades 1 1 1 "Mobility" "x"
kind mobility passive
effect mobility jump_speed 0.5
effect mobility sprint_speed 0.5
effect mobility dodge_distance 0.5
effect mobility dodge_stamina 0.5
)"));
    SkillState sk; sk.ranks["mobility"] = 1;
    SurvivalState sv; sv.stamina = 100.0f; Player p; p.grounded = true;
    PlayerInput in; in.press(Act::Dodge);
    Combat_MoveStepFor(sv, p, sk, "", SimDt(), in);
    EXPECT_FLOAT_EQ(p.jumpSpeed, 7.5f);     // 5.0f x 1.5
    EXPECT_FLOAT_EQ(p.runMultiplier, 3.0f); // 2.0f x 1.5
    EXPECT_FLOAT_EQ(sv.stamina, 70.0f);     // cost 20 x 1.5
    EXPECT_FLOAT_EQ(p.dodgeLeft, 0.45f);
    EXPECT_FLOAT_EQ(p.dodgeSpeed, 10.0f);   // 3.0f x 1.5 / 0.45f
    // the check scales too: 25 < the 30 cost
    SurvivalState sv2; sv2.stamina = 25.0f; Player p2; p2.grounded = true;
    PlayerInput in2; in2.press(Act::Dodge);
    Combat_MoveStepFor(sv2, p2, sk, "", SimDt(), in2);
    EXPECT_FLOAT_EQ(p2.dodgeLeft, 0.0f);
    EXPECT_FLOAT_EQ(sv2.stamina, 25.0f);
}

TEST(Combat, RareArmourReducesAHit) {
    ASSERT_TRUE(Armour_Load());
    SurvivalState sv;
    Player p;
    Armour_Dress(sv.worn, "bronze");
    sv.worn.data[1] = ItemData::Set(ItemData::Set(Armour_DefaultData("bronze"), "r", "2"), "a", "res_slash:60,flat_armour:1200");
    Combat_RefreshArmour(sv, 0.0f);
    DamageEvent e; e.amount = 10.0f; e.type = DamageType::Slash; e.kind = DamageKind::Melee;
    const DamageResult r = Combat_DamageFor(sv, p, e);
    EXPECT_NEAR(r.dealt, 10.0f * (1.0f - 0.474f) - 2.48f, 0.05f);
    EXPECT_LT(r.dealt, 10.0f * (1.0f - 0.45f) - 2.0f);
}


TEST(Combat, ArmourAddsPoiseAndLoad) {
    ASSERT_TRUE(Armour_Load());
    SurvivalState sv;
    Player p;
    Armour_Dress(sv.worn, "bronze");
    Combat_RefreshArmour(sv, 4.0f);
    EXPECT_NEAR(sv.loadKg, 16.0f + 4.0f, 0.1f);
    EXPECT_EQ(sv.loadClass, LoadClass::Medium);
    EXPECT_NEAR(sv.staminaScale, 1.25f, 0.01f);

    DamageEvent e; e.amount = 10.0f; e.type = DamageType::Blunt; e.kind = DamageKind::Melee;
    Combat_DamageFor(sv, p, e);
    EXPECT_NEAR(sv.poise.max, Poise_PlayerMax(2.0f) + 3.0f, 0.05f);
}

TEST(Combat, ArmourWearsOnHitsAndBreaks) {
    ASSERT_TRUE(Armour_Load());
    SurvivalState sv;
    Player p;
    Armour_Dress(sv.worn, "leather");
    for (int i = 0; i < kArmourSlots; ++i) // one stroke from breaking
        sv.worn.data[i] = ItemData::SetInt(sv.worn.data[i], "w", ArmourStatsOf(sv.worn.id[i], sv.worn.data[i]).durability - 1);
    Combat_RefreshArmour(sv, 0.0f);
    DamageEvent e; e.amount = 10.0f; e.type = DamageType::Blunt; e.kind = DamageKind::Melee;
    const DamageResult r = Combat_DamageFor(sv, p, e);
    EXPECT_LT(r.dealt, 10.0f);
    for (int i = 0; i < kArmourSlots; ++i) EXPECT_TRUE(ArmourStatsOf(sv.worn.id[i], sv.worn.data[i]).broken());
    sv.health = 100.0f;
    Combat_RefreshArmour(sv, 0.0f);
    const DamageResult r2 = Combat_DamageFor(sv, p, e);
    EXPECT_NEAR(r2.dealt, 10.0f, 0.01f);
    for (int i = 0; i < kArmourSlots; ++i) EXPECT_TRUE(ArmourStatsOf(sv.worn.id[i], sv.worn.data[i]).broken()) << "already broken: stays worn, protects nothing";
}

// (#3684) The hit-stop length: floor, damage and mass add, cap, intensity factors.
TEST(Combat, ArmourBreakIsCaptionedAndSoundedNotToasted) {
    ASSERT_TRUE(Armour_Load());
    SurvivalState saved = LocalSession().survival; // normal health/dead state, restored below
    Player p;
    Armour_Dress(LocalSession().survival.worn, "leather");
    for (int i = 0; i < kArmourSlots; ++i)
        LocalSession().survival.worn.data[i] = ItemData::SetInt(LocalSession().survival.worn.data[i], "w", ArmourStatsOf(LocalSession().survival.worn.id[i], LocalSession().survival.worn.data[i]).durability - 1);
    Combat_RefreshArmour(LocalSession().survival, 0.0f);
    const SubtitleLevel lvl = Subtitles_Level();
    Subtitles_SetLevel(SubtitleLevel::All);
    const int t0 = GameUI_TestToastCount();
    const int p0 = Audio_TestPlayCount();
    DamageEvent e; e.amount = 10.0f; e.type = DamageType::Blunt; e.kind = DamageKind::Melee;
    Combat_DamageFor(LocalSession().survival, p, e);
    EXPECT_EQ(GameUI_TestToastCount(), t0);
    EXPECT_EQ(Audio_TestPlayCount(), p0 + 1);
    float ang = 0.0f; bool dir = false;
    EXPECT_TRUE(Subtitles_DebugLine("Your head armour breaks", &ang, &dir));
    Subtitles_SetLevel(lvl);
    LocalSession().survival = saved;
}

TEST(Combat, RemoteArmourBreakIsSilent) { // (#4024) a joined player's break cues nobody on the host
    ASSERT_TRUE(Armour_Load());
    SurvivalState sv;
    Player p;
    Armour_Dress(sv.worn, "leather");
    for (int i = 0; i < kArmourSlots; ++i)
        sv.worn.data[i] = ItemData::SetInt(sv.worn.data[i], "w", ArmourStatsOf(sv.worn.id[i], sv.worn.data[i]).durability - 1);
    Combat_RefreshArmour(sv, 0.0f);
    const SubtitleLevel lvl = Subtitles_Level();
    Subtitles_SetLevel(SubtitleLevel::All);
    Subtitles_Remove("Your head armour breaks");
    const int p0 = Audio_TestPlayCount();
    DamageEvent e; e.amount = 10.0f; e.type = DamageType::Blunt; e.kind = DamageKind::Melee;
    Combat_DamageFor(sv, p, e);
    EXPECT_EQ(Audio_TestPlayCount(), p0);
    float ang = 0.0f; bool dir = false;
    EXPECT_FALSE(Subtitles_DebugLine("Your head armour breaks", &ang, &dir));
    Subtitles_SetLevel(lvl);
}

TEST(Combat, HitStopScalesWithDamageAndMass) {
    EXPECT_NEAR(HitStopSeconds(0.0f, 0.0f, 2), 0.040f, 1e-6f);      // dagger tap: the floor
    EXPECT_NEAR(HitStopSeconds(3.0f, 0.5f, 2), 0.0535f, 1e-6f);     // knife: 40 + 6 + 7.5 ms
    EXPECT_NEAR(HitStopSeconds(30.0f, 3.0f, 2), 0.145f, 1e-6f);     // hammer: 40 + 60 + 45 ms
    EXPECT_LT(HitStopSeconds(3.0f, 0.5f, 2), HitStopSeconds(30.0f, 3.0f, 2));
    EXPECT_NEAR(HitStopSeconds(100.0f, 10.0f, 2), 0.160f, 1e-6f);   // the cap
    EXPECT_FLOAT_EQ(HitStopSeconds(30.0f, 3.0f, 0), 0.0f);          // Off
    EXPECT_NEAR(HitStopSeconds(30.0f, 3.0f, 1), 0.0725f, 1e-6f);    // Low: half
    EXPECT_NEAR(HitStopSeconds(30.0f, 3.0f, 3), 0.2175f, 1e-6f);    // High: x1.5
}

TEST(Combat, HitStopLongerPause) { // (#3684) heavy weapon pause outlives the old fixed 70 ms; empty hands don't
    UnitTest::EnsureItemDB();
    const int saved = settings.hitStop;
    settings.hitStop = 3; // High
    PlayerSession s;
    s.survival.lastDealtAt = SimTime() - 0.09; // 90 ms ago
    EXPECT_FALSE(Combat_HitStop(s, false)); // empty hands: 77 ms, over
    s.inventory.grid()[Inventory::kGrid + s.hotbar.selected] = InvSlot{ "iron_hammer", 1 };
    EXPECT_TRUE(Combat_HitStop(s, false));  // hammer: 2.0 kg (Mace poise 20); 111 ms, still in
    settings.hitStop = saved;
}

TEST(Combat, HitStopUsesRecordedDealtDamage) {
    UnitTest::EnsureItemDB();
    const int saved = settings.hitStop;
    settings.hitStop = 2; // Normal
    PlayerSession s; // empty hands: bare-hands damage 2.0, mass 0.5 kg -> 40 + 4 + 7.5 = 51.5 ms
    s.survival.lastDealtAt = SimTime() - 0.08; // 80 ms ago
    s.survival.lastDealtDamage = -1.0f;
    EXPECT_FALSE(Combat_HitStop(s, false)); // nothing recorded: fallback ends at 51.5 ms, 80 ms elapsed, over
    s.survival.lastDealtDamage = 40.0f; // a crit: 40 + 80 + 7.5 = 127.5 ms
    EXPECT_TRUE(Combat_HitStop(s, false)); // 80 ms < 127.5 ms: the recorded damage lengthens the pause
    s.survival.lastDealtAt = SimTime() - 0.049; // 49 ms ago: between a 0-damage pause (47.5 ms) and the fallback (51.5 ms)
    s.survival.lastDealtDamage = -1.0f;
    EXPECT_TRUE(Combat_HitStop(s, false));  // nothing recorded: the weapon's base damage
    s.survival.lastDealtDamage = 0.0f;
    EXPECT_FALSE(Combat_HitStop(s, false)); // fully resisted: 0 damage, not the base damage
    settings.hitStop = saved;
}

// (#3684) Trauma shake: add clamps to 0..1, decay is linear and floors at 0; the scale table is Off/Low/Normal/High.
TEST(TraumaShake, AddClampsAndDecaysLinearly) {
    TraumaShake x;
    x.add(0.6f); EXPECT_NEAR(x.trauma, 0.6f, 1e-6f);
    x.add(0.8f); EXPECT_NEAR(x.trauma, 1.0f, 1e-6f);            // clamps at 1
    x.step(0.5f); EXPECT_NEAR(x.trauma, 1.0f - kTraumaDecay * 0.5f, 1e-5f); // linear decay
    x.step(10.0f); EXPECT_NEAR(x.trauma, 0.0f, 1e-6f);          // floors at 0
    x.add(-1.0f); EXPECT_NEAR(x.trauma, 0.0f, 1e-6f);           // add never goes below 0
    EXPECT_FLOAT_EQ(kShakeScales[0], 0.0f); EXPECT_FLOAT_EQ(kShakeScales[1], 0.5f);
    EXPECT_FLOAT_EQ(kShakeScales[2], 1.0f); EXPECT_FLOAT_EQ(kShakeScales[3], 1.5f);
}
TEST(TraumaShake, OffsetIsSquaredTraumaSmoothNoise) {
    TraumaShake x; // scale 1
    EXPECT_NEAR(Vector3Length(x.offset(0.7f)), 0.0f, 1e-6f); // no trauma: no shake
    x.add(1.0f);
    const Vector3 full = x.offset(0.7f);
    EXPECT_LE(Vector3Length(full), 2.0f * kShakeMaxAngle);          // noise in [-1,1]: |offset| <= sqrt(3)*kShakeMaxAngle
    x.step(10.0f); x.add(0.5f);
    const Vector3 half = x.offset(0.7f);
    EXPECT_NEAR(Vector3Length(half), Vector3Length(full) * 0.25f, 1e-4f); // squared: half trauma, quarter amplitude
    x.scale = 0.5f;
    EXPECT_NEAR(Vector3Length(x.offset(0.7f)), Vector3Length(half) * 0.5f, 1e-4f); // scale is linear
    EXPECT_LT(Vector3Distance(x.offset(0.701f), x.offset(0.7f)), 0.05f * kShakeMaxAngle); // smooth: 1 ms barely moves it
}
TEST(TraumaShake, ResetClearsTraumaState) { // (#3684) a new world starts with no shake
    gTrauma.add(1.0f); gTrauma.scale = 1.5f; gTraumaAt = 5.0; gTraumaHitAt = 4.0;
    Combat_Reset();
    EXPECT_FLOAT_EQ(gTrauma.trauma, 0.0f);
    EXPECT_FLOAT_EQ(gTrauma.scale, 1.0f);
    EXPECT_DOUBLE_EQ(gTraumaAt, -1e9);
    EXPECT_DOUBLE_EQ(gTraumaHitAt, -1e9);
}

// (#5638) A thief leaves a pile with a pack alone; a decayed grave takes its pack's contents with it.
TEST(Combat, PacksAreNotStolenAndGoWithADecayedGrave) {
    Combat_Reset();
    Packs_Host() = PackTable{};
    const uint32_t pk = Packs_Host().create(0);
    InvSlot pouch{ "stone", 100 }; // any known item: the record makes it a pack (the pouch item is slice 2)
    pouch.data = ItemData::SetInt("", "pk", (int)pk);
    ASSERT_TRUE(Combat_DropFor("terra", { 0, 60000, 0 }, pouch, "alice-uuid"));
    Vector3 at{};
    std::vector<InvSlot> taken;
    EXPECT_FALSE(Combat_PileNear("terra", { 0, 60000, 0 }, 5.0f, at));
    EXPECT_FALSE(Combat_TakePileNear("terra", { 0, 60000, 0 }, 5.0f, taken));
    Combat_Reset();
    SaveAndLoad("grave terra 0 60000 0 -1 1 stone|pk=" + std::to_string(pk) + " 100 Grave 1\ngrave_mp 1 100 100 0 alice-uuid\n");
    EXPECT_EQ(Combat_UpdateGraveOwners({}, 101), 0);
    EXPECT_EQ(Packs_Host().packs.count(pk), 1u);
    EXPECT_EQ(Combat_UpdateGraveOwners({}, 100 + kGraveDecaySeconds + 1), 1);
    EXPECT_EQ(Packs_Host().packs.count(pk), 0u);
    Packs_Host() = PackTable{};
    Combat_Reset();
}

TEST(Combat, DeathTakesTenthFromPackOnly) {
    UnitTest::EnsureItemDB();
    const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table;
    const uint32_t n = table.create(0);
    InvSlot& pouch = inv.grid()[Inventory::kGrid];
    pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    table.packs[n].cells[0] = { "stone", 25000, -1 };
    Player p;
    EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_EQ(table.packs[n].cells[0].centi, 22500);
    EXPECT_FALSE(pouch.empty()); EXPECT_EQ(pouch.data, ItemData::SetInt("", "pk", (int)n));
    worldDifficulty = saved;
}

TEST(Combat, DeathWithoutPackStillTakesTenth) {
    UnitTest::EnsureItemDB();
    const int saved = worldDifficulty; worldDifficulty = 1;
    Inventory inv; inv.add("stone", 250);
    Player p;
    EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_EQ(inv.count("stone"), 225);
    worldDifficulty = saved;
}

TEST(Combat, DeathSplitStackTakesTenthOfCombined) {
    UnitTest::EnsureItemDB();
    const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table;
    const uint32_t n = table.create(0);
    InvSlot& pouch = inv.grid()[Inventory::kGrid];
    pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    inv.add("stone", 100);
    table.packs[n].cells[0] = { "stone", 15000, -1 };
    Player p;
    EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    int64_t plain = 0; for (const InvSlot& s : inv.grid()) if (s.id == "stone" && !s.hasData()) plain += s.centi;
    EXPECT_EQ(plain, 7500); // 100 + 150 combined, tenth (25) taken from inventory first
    EXPECT_EQ(table.packs[n].cells[0].centi, 15000);
    EXPECT_FALSE(pouch.empty());
    worldDifficulty = saved;
}

TEST(Combat, DeathGraveKeepsPackContentsWhole) {
    UnitTest::EnsureItemDB();
    Combat_Reset();
    const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table;
    const uint32_t n = table.create(0);
    InvSlot& pouch = inv.grid()[Inventory::kGrid];
    pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    table.packs[n].cells[0] = { "stone", 25000, -1 };
    Planetoid body("terra", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 7u, 20.0f);
    Player p; p.nearest = &body; p.position = DVec3{0,60000,0};
    EXPECT_TRUE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Grave, false));
    EXPECT_EQ(table.packs.count(n), 1u);
    EXPECT_EQ(table.packs[n].cells[0].centi, 25000);
    Combat_Reset();
    worldDifficulty = saved;
}

TEST(Combat, DeathPeacefulKeepsPackStacks) {
    UnitTest::EnsureItemDB();
    const int saved = worldDifficulty; worldDifficulty = 0;
    PackTable table; Inventory inv; inv.packs = &table;
    const uint32_t n = table.create(0);
    InvSlot& pouch = inv.grid()[Inventory::kGrid];
    pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    inv.add("stone", 100);
    table.packs[n].cells[0] = { "stone", 25000, -1 };
    Player p;
    EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    int64_t plain = 0; for (const InvSlot& s : inv.grid()) if (s.id == "stone" && !s.hasData()) plain += s.centi;
    EXPECT_EQ(plain, 10000);
    EXPECT_EQ(table.packs[n].cells[0].centi, 25000);
    EXPECT_FALSE(pouch.empty());
    worldDifficulty = saved;
}

TEST(Combat, DeathTenthTotalSmallStacksNoPack) {
    UnitTest::EnsureItemDB(); const int saved = worldDifficulty; worldDifficulty = 1;
    Inventory inv; for (int i = 0; i < 10; ++i) inv.grid()[i] = InvSlot{ "stone", 900 };
    Player p; EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_TRUE(inv.grid()[0].empty());
    for (int i = 1; i < 10; ++i) EXPECT_EQ(inv.grid()[i].centi, 900);
    worldDifficulty = saved;
}

TEST(Combat, DeathTenthTotalSmallStacksEmptyOpenPouch) {
    UnitTest::EnsureItemDB(); const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table; const uint32_t n = table.create(0);
    for (int i = 0; i < 10; ++i) inv.grid()[i] = InvSlot{ "stone", 900 };
    InvSlot& pouch = inv.grid()[Inventory::kGrid]; pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    Player p; EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_TRUE(inv.grid()[0].empty());
    for (int i = 1; i < 10; ++i) EXPECT_EQ(inv.grid()[i].centi, 900);
    EXPECT_FALSE(pouch.empty());
    worldDifficulty = saved;
}

TEST(Combat, DeathTenthTotalSpreadInventoryAndPouch) {
    UnitTest::EnsureItemDB(); const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table; const uint32_t n = table.create(0);
    inv.grid()[0] = InvSlot{ "stone", 4500 };
    InvSlot& pouch = inv.grid()[Inventory::kGrid]; pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    table.packs[n].cells[0] = { "stone", 4500, -1 };
    Player p; EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_EQ(inv.grid()[0].centi, 3600);
    EXPECT_EQ(table.packs[n].cells[0].centi, 4500);
    worldDifficulty = saved;
}

TEST(Combat, DeathTenthTotalClosedPouch) {
    UnitTest::EnsureItemDB(); const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table;
    const uint32_t n0 = table.create(0), n1 = table.create(0), n2 = table.create(0);
    inv.grid()[0] = InvSlot{ "stone", 4500 };
    for (int k = 0; k < 3; ++k) {
        InvSlot& pouch = inv.grid()[Inventory::kGrid + k]; pouch = InvSlot{ "stone", 100 };
        pouch.data = ItemData::SetInt("", "pk", (int)(k == 0 ? n0 : k == 1 ? n1 : n2));
    }
    table.packs[n2].cells[0] = { "stone", 4500, -1 };
    Player p; EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_EQ(inv.grid()[0].centi, 3600);
    EXPECT_EQ(table.packs[n2].cells[0].centi, 4500);
    worldDifficulty = saved;
}

TEST(Combat, DeathTenthTotalTakesFromClosedPouch) {
    UnitTest::EnsureItemDB(); const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table;
    const uint32_t n0 = table.create(0), n1 = table.create(0), n2 = table.create(0);
    inv.grid()[0] = InvSlot{ "stone", 100 };
    for (int k = 0; k < 3; ++k) {
        InvSlot& pouch = inv.grid()[Inventory::kGrid + k]; pouch = InvSlot{ "stone", 100 };
        pouch.data = ItemData::SetInt("", "pk", (int)(k == 0 ? n0 : k == 1 ? n1 : n2));
    }
    table.packs[n0].cells[0] = { "stone", 200, -1 };
    table.packs[n2].cells[0] = { "stone", 8700, -1 };
    Player p; EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_TRUE(inv.grid()[0].empty());
    EXPECT_TRUE(table.packs[n0].cells[0].id.empty()); EXPECT_EQ(table.packs[n0].cells[0].centi, 0);
    EXPECT_EQ(table.packs[n2].cells[0].centi, 8100);
    worldDifficulty = saved;
}

TEST(Combat, DeathTenthTotalSpillsIntoPack) {
    UnitTest::EnsureItemDB(); const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table; const uint32_t n = table.create(0);
    inv.grid()[0] = InvSlot{ "stone", 500 };
    InvSlot& pouch = inv.grid()[Inventory::kGrid]; pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    table.packs[n].cells[0] = { "stone", 900, -1 }; table.packs[n].cells[1] = { "stone", 7600, -1 };
    Player p; EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_TRUE(inv.grid()[0].empty());
    EXPECT_EQ(table.packs[n].cells[0].centi, 500); // take 900: 500 from inventory, 400 from this cell
    EXPECT_EQ(table.packs[n].cells[1].centi, 7600);
    worldDifficulty = saved;
}

TEST(Combat, DeathTenthTotalPackCellEmptied) {
    UnitTest::EnsureItemDB(); const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table; const uint32_t n = table.create(0);
    inv.grid()[0] = InvSlot{ "stone", 100 };
    InvSlot& pouch = inv.grid()[Inventory::kGrid]; pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    table.packs[n].cells[0] = { "stone", 500, -1 }; table.packs[n].cells[1] = { "stone", 8400, -1 };
    Player p; EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_TRUE(inv.grid()[0].empty());
    EXPECT_TRUE(table.packs[n].cells[0].id.empty()); EXPECT_EQ(table.packs[n].cells[0].centi, 0);
    EXPECT_EQ(table.packs[n].cells[1].centi, 8100);
    worldDifficulty = saved;
}

TEST(Combat, DeathTenthTotalFractional) {
    UnitTest::EnsureItemDB(); const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table; const uint32_t n = table.create(0);
    inv.grid()[0] = InvSlot{ "stone", 1550 };
    InvSlot& pouch = inv.grid()[Inventory::kGrid]; pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    table.packs[n].cells[0] = { "stone", 4450, -1 };
    Player p; EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, false));
    EXPECT_EQ(inv.grid()[0].centi, 950);
    EXPECT_EQ(table.packs[n].cells[0].centi, 4450);
    worldDifficulty = saved;
}

TEST(Combat, DeathTenthTotalToastCountsAll) {
    UnitTest::EnsureItemDB(); const int saved = worldDifficulty; worldDifficulty = 1;
    PackTable table; Inventory inv; inv.packs = &table; const uint32_t n = table.create(0);
    inv.grid()[0] = InvSlot{ "stone", 10000 };
    InvSlot& pouch = inv.grid()[Inventory::kGrid]; pouch = InvSlot{ "stone", 100 }; pouch.data = ItemData::SetInt("", "pk", (int)n);
    table.packs[n].cells[0] = { "stone", 10000, -1 };
    Player p; EXPECT_FALSE(Combat_OnDeathFor(inv, nullptr, p, "", DeathDrops::Difficulty, true));
    EXPECT_EQ(GameUI_TestLastToast(), "You lost 20 items and your tools took wear");
    worldDifficulty = saved;
}

// (#3553) The time since the save does not count against a grave's owner.
TEST(Combat, GraveDecaySkipsTheTimeSinceTheSave3553) {
    Combat_Reset();
    const int64_t now = WallNow(), day = 24 * 3600;
    const std::string seen = std::to_string(now - 20 * day);
    SaveAndLoad("grave terra 0 60000 0 -1 1 stone 100 Grave 1\ngrave_mp 1 " + seen + " " + seen + " 0 alice-uuid\n");
    Combat_LoadDone(now - 15 * day); // 5 days away when saved
    EXPECT_EQ(Combat_UpdateGraveOwners({}, now + 8 * day), 0);
    EXPECT_EQ(Combat_UpdateGraveOwners({}, now + 10 * day), 1);
    Combat_Reset();
}
#endif

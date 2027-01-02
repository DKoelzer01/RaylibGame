// Combat step 2 (#1216): see melee.h.
#include "melee.h"
#include "composed.h"
#include "gear.h"
#include "tools.h"
#include "itemdata.h"
#include "combat.h"
#include "rangedweapons.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>

using namespace MeleeTune;

bool Combat2_On() {
    static const bool on = !(getenv("RAYLIBGAME_COMBAT2") && getenv("RAYLIBGAME_COMBAT2")[0] == '0');
    return on;
}

// The combat doc's table (2.2, light timings in ms: wind-up / hit window / recovery). Poise: low 5, medium 10, medium-high
// 14, high 20, very high 30 (guess; #1217 tunes them). Arcs are a guess: generous, the doc's "first-person aim".
static const WeaponSpec kWeapons[(int)WeaponClass::Count] = {
    { "tools",      0.25f, 0.10f, 0.30f, 1.6f, DamageType::Blunt,  6.0f,  5.0f,  70.0f, false },
    { "knife",      0.18f, 0.09f, 0.22f, 1.5f, DamageType::Slash,  6.0f,  5.0f,  70.0f, false },
    { "sword",      0.30f, 0.12f, 0.35f, 2.0f, DamageType::Slash, 10.0f, 10.0f, 100.0f, false },
    { "axe",        0.38f, 0.12f, 0.45f, 2.0f, DamageType::Slash, 12.0f, 14.0f,  90.0f, false },
    { "mace",       0.45f, 0.13f, 0.55f, 1.9f, DamageType::Blunt, 14.0f, 20.0f,  80.0f, false },
    { "spear",      0.35f, 0.11f, 0.40f, 2.8f, DamageType::Pierce, 10.0f, 10.0f, 20.0f, false },
    { "two-handed", 0.60f, 0.15f, 0.70f, 2.4f, DamageType::Slash, 20.0f, 30.0f, 120.0f, true },
};

const WeaponSpec& Weapon_Spec(WeaponClass c) { return kWeapons[std::clamp((int)c, 0, (int)WeaponClass::Count - 1)]; }

WeaponClass Weapon_ClassOf(const std::string& id) {
    auto has = [&](const char* w) { return id.find(w) != std::string::npos; };
    if (has("greatsword") || has("maul")) return WeaponClass::TwoHanded;
    if (has("knife") || has("dagger")) return WeaponClass::Knife;
    if (has("sword")) return WeaponClass::Sword;
    if (has("axe") && !has("pickaxe")) return WeaponClass::Axe;
    if (has("mace") || has("hammer") || has("club")) return WeaponClass::Mace;
    if (has("spear")) return WeaponClass::Spear;
    return WeaponClass::Tools;
}

float Weapon_TimeScale(const std::string& id, const std::string& data) {
    if (!Composed_Is(id)) return 1.0f;
    const ComposedStats s = Composed_Stats(id, data), ref = Composed_Stats(id, Composed_MakeData("iron"));
    if (!s.valid || !ref.valid || ref.weight <= 0.0f) return 1.0f;
    return std::clamp(powf(s.weight / ref.weight, 0.35f), 0.85f, 1.2f) / (1.0f + s.mods.get("atk_speed")); // GUESS: the exponent and the clamp (#1219)
}

WeaponSpec Weapon_SpecOf(const std::string& id, const std::string& data) {
    WeaponSpec w = Weapon_Spec(Weapon_ClassOf(id));
    const float k = Weapon_TimeScale(id, data);
    w.windUp *= k; w.hit *= k; w.recovery *= k;
    return w;
}

// (#2232) A gems.txt status word as the hit's StatusKind; "none" and anything unknown: None.
static StatusKind GemStatusOf(const std::string& w) {
    if (w == "burn") return StatusKind::Burn;
    if (w == "chill") return StatusKind::Chill;
    if (w == "shock") return StatusKind::Shock;
    if (w == "bleed") return StatusKind::Bleed;
    if (w == "poison") return StatusKind::Poison;
    return StatusKind::None;
}

GemEffect Weapon_GemEffect(const std::string& id, const std::string& data) {
    GemEffect g;
    if (!Composed_Is(id)) return g;
    const ComposedStats s = Composed_Stats(id, data);
    for (const std::string& gem : s.gems) {
        const GemDef* d = Composed_Gem(gem); // (#2232) the gem's row in resources/data/gems.txt
        if (!d) continue;
        if (g.status == StatusKind::None) g.status = GemStatusOf(d->status); // the first status gem sets the hit's effect (GUESS)
        if (d->poise != 1.0f) g.poiseScale *= d->poise; // quartz x1.5 (GUESS)
    }
    g.poiseScale *= 1.0f + s.mods.get("poise_dmg");
    return g;
}

// (#3368) The copy's added elemental damage (the add_heat, add_cold or add_energy affix, flat points per light hit): its type and amount; amount 0 when it has none. The first of heat, cold, energy that is present.
// (#3386) A bow or sling copy reads the ranged rows through Gear_ModsOf("ranged", data).
AddedDamage Weapon_AddedDamage(const std::string& id, const std::string& data) {
    GearMods mods;
    if (Composed_Is(id)) { const ComposedStats s = Composed_Stats(id, data); if (!s.valid) return {}; mods = s.mods; }
    else if (Launcher_ForItem(id)) mods = Gear_ModsOf("ranged", data); // (#3386) a launcher copy: the `ranged` affix rows
    else return {};
    const float heat = mods.get("add_heat");
    if (heat > 0.0f) return { heat, DamageType::Heat };
    const float cold = mods.get("add_cold");
    if (cold > 0.0f) return { cold, DamageType::Cold };
    const float energy = mods.get("add_energy");
    if (energy > 0.0f) return { energy, DamageType::Energy };
    return {};
}

// (#3356) The copy's crit stats: its crit_chance affix plus the knife's base crit; crit_dmg is the bonus on the x1.5 base.
CritStats Weapon_CritStats(const std::string& id, const std::string& data) {
    GearMods mods;
    if (Composed_Is(id)) { const ComposedStats s = Composed_Stats(id, data); if (s.valid) mods = s.mods; }
    else if (Launcher_ForItem(id)) mods = Gear_ModsOf("ranged", data); // (#3386) a launcher copy: the `ranged` affix rows
    CritStats c;
    c.chance = mods.get("crit_chance") + (Weapon_ClassOf(id) == WeaponClass::Knife ? kKnifeBaseCrit : 0.0f);
    c.bonus = mods.get("crit_dmg");
    return c;
}

// (#3351) A light swing's stamina cost scaled by the copy's stamina_cost affix.
float Weapon_StaminaScale(const std::string& id, const std::string& data) {
    if (!Composed_Is(id)) return 1.0f;
    const ComposedStats s = Composed_Stats(id, data);
    if (!s.valid) return 1.0f;
    return std::clamp(1.0f - s.mods.get("stamina_cost"), 0.5f, 1.0f);
}

DamageEvent Weapon_HitEvent(const std::string& id, const std::string& data, bool heavy, bool fromBehind, CritStats skillCrit) {
    DamageEvent e;
    e.amount = Weapon_BaseDamage(id, data) * (heavy ? MeleeTune::kHeavyDamage : 1.0f); // (#1509) as Melee_Damage / Melee_Poise do
    e.kind = DamageKind::Melee;
    e.type = Weapon_TypeOf(id);
    e.poise = Weapon_SpecOf(id, data).poise * (heavy ? MeleeTune::kHeavyPoise : 1.0f);
    e.heavy = heavy;
    e.fromBehind = fromBehind;
    const GemEffect g = Weapon_GemEffect(id, data);
    if (g.status != StatusKind::None) e.status = g.status;
    e.poise *= g.poiseScale;
    const AddedDamage ad = Weapon_AddedDamage(id, data);
    if (ad.amount > 0.0f) {
        e.extraAmount = ad.amount * (heavy ? MeleeTune::kHeavyDamage : 1.0f);
        e.extraType = ad.type;
    } // (#3368) a heavy swing scales it like the primary (GUESS)
    CritStats cs = Weapon_CritStats(id, data); cs.chance += skillCrit.chance; cs.bonus += skillCrit.bonus; // (#3433) plus the skill perks
    Crit_Roll(e, cs); // (#3356) both components, heavy already included
    return e;
}

float Weapon_BaseDamage(const std::string& id, const std::string& data) {
    if (Composed_Is(id)) { // (#1219) a composed copy: from its head (3 + 3 x hardness) and quality
        const ComposedStats s = Composed_Stats(id, data);
        if (s.valid) return s.damage;
    }
    const ToolSpec t = ToolOf(id, data);
    return t.type == ToolType::Hands ? 2.0f : 3.0f + 3.0f * t.tier;
}

DamageType Weapon_TypeOf(const std::string& id) {
    if (id.find("pickaxe") != std::string::npos) return DamageType::Pierce;
    return Weapon_Spec(Weapon_ClassOf(id)).type;
}

float Weapon_HeadMass(const std::string& id, const std::string& data) {
    if (Composed_Is(id)) {
        const ComposedStats s = Composed_Stats(id, data);
        if (s.valid) { const PartMaterial* head = Composed_Material(s.head); if (head) return 0.4f * head->density; } // (#3684) the head term of s.weight
    }
    switch (Weapon_ClassOf(id)) { // (#3684) GUESS fallbacks for non-composed items
        case WeaponClass::Knife: return 0.5f; case WeaponClass::Sword: return 1.0f; case WeaponClass::Axe: return 1.2f;
        case WeaponClass::Mace: return 1.5f; case WeaponClass::Spear: return 0.8f; case WeaponClass::TwoHanded: return 2.0f;
        default: return 0.7f; }
}
float Melee_HitMassBudget(float headMassKg, bool heavy) { return std::max(0.0f, headMassKg) * kHitMassPerHeadKg * (heavy ? kHeavyDamage : 1.0f); } // (#3684) GUESS
void Melee_ResetHitBudget(MeleeState& s, float headMassKg, bool heavy) { s.hitBudget = Melee_HitMassBudget(headMassKg, heavy); s.hitBudgetHits = 0; }
bool Melee_SpendHitBudget(MeleeState& s, float targetMassKg) {
    if (s.hitBudgetHits > 0 && s.hitBudget <= 0.0f) return false; // (#3684) spent: the first target always lands
    s.hitBudget -= std::max(0.0f, targetMassKg); ++s.hitBudgetHits; return true; }
float Melee_WindUpTime(const MeleeState& s, const WeaponSpec& w) { return s.heavy ? w.windUp * kHeavyWindUp : w.windUp; }
bool Melee_HyperArmour(const MeleeState& s, const WeaponSpec& w) { return s.phase == MeleePhase::WindUp && (s.heavy || w.twoHanded); }
float Melee_Damage(float base, const MeleeState& s) { return s.heavy ? base * kHeavyDamage : base; }
float Melee_Poise(const MeleeState& s, const WeaponSpec& w) { return s.heavy ? w.poise * kHeavyPoise : w.poise; }
bool Melee_Struck(const MeleeState& s, uint64_t id) { return std::find(s.struck.begin(), s.struck.end(), id) != s.struck.end(); }

float Melee_SweepAngle(const MeleeState& s, const WeaponSpec& w, float f) {
    const float half = 0.5f * w.arcDeg * DEG2RAD;
    const float a = half - 2.0f * half * std::clamp(f, 0.0f, 1.0f); // right to left
    return s.chain == 1 ? -a : a;                                     // the chained light comes back
}

MeleeStep Melee_Step(MeleeState& s, const WeaponSpec& w, const MeleeInput& in, float dt) {
    MeleeStep o;
    auto start = [&](int chain) {
        if (in.stamina - o.cost < w.stamina) { o.tired = true; s.phase = MeleePhase::Idle; s.chain = 0; s.queued = false; return false; }
        s.phase = MeleePhase::WindUp; s.t = 0.0f; s.heavy = false; s.chain = chain; s.queued = false; s.sweep = 0.0f;
        s.struck.clear();
        o.started = true; o.cost += w.stamina; ++s.swings;
        return true;
    };
    auto cancel = [&]() { s.phase = MeleePhase::Idle; s.t = 0.0f; s.chain = 0; s.queued = false; s.heavy = false; o.cancelled = true; };

    if (s.phase == MeleePhase::Idle) {
        if (!in.pressed || !start(0)) return o;
    } else {
        // Cancels and interrupts, judged as the step begins.
        if (s.phase == MeleePhase::WindUp) {
            if ((in.block || in.dodge) && s.t < 0.5f * Melee_WindUpTime(s, w)) { cancel(); return o; }
            if (in.interrupted && !Melee_HyperArmour(s, w)) { cancel(); return o; }
        }
        if (s.phase == MeleePhase::Recovery && in.dodge && s.t >= kDodgeCancelFrom * w.recovery) { cancel(); o.finished = true; return o; }
        // A light pressed during the first light's hit window or recovery chains (one chain only; heavies don't chain).
        if (in.pressed && (s.phase == MeleePhase::Hit || s.phase == MeleePhase::Recovery) && !s.heavy && s.chain == 0) s.queued = true;
    }

    float left = dt;
    for (int guard = 0; left > 1e-7f && guard < 8; ++guard) {
        if (s.phase == MeleePhase::WindUp) {
            const float end = Melee_WindUpTime(s, w);
            const float d = std::min(left, end - s.t);
            s.t += d; left -= d;
            if (s.t < end - 1e-6f) break;
            // The light wind-up ends: still held, it grows into a heavy (when the stamina for it is there).
            const float extra = w.stamina * (kHeavyStamina - 1.0f);
            if (!s.heavy && in.held && !in.noHeavy && in.stamina - o.cost >= extra) { // (#3433) keystone drawback
                s.heavy = true; o.becameHeavy = true; o.cost += extra; ++s.heavies;
                continue;
            }
            s.phase = MeleePhase::Hit; s.t = 0.0f; s.sweep = 0.0f;
        } else if (s.phase == MeleePhase::Hit) {
            const float from = s.t / w.hit;
            const float d = std::min(left, w.hit - s.t);
            s.t += d; left -= d;
            const float to = std::min(1.0f, s.t / w.hit);
            if (!o.sweeping) o.sweepFrom = from;
            o.sweeping = true; o.sweepTo = to; s.sweep = to;
            if (s.t < w.hit - 1e-6f) break;
            s.phase = MeleePhase::Recovery; s.t = 0.0f;
        } else if (s.phase == MeleePhase::Recovery) {
            const float end = s.queued ? kChainAt * w.recovery : w.recovery;
            const float d = std::min(left, std::max(0.0f, end - s.t));
            s.t += d; left -= d;
            if (s.t < end - 1e-6f) break;
            if (s.queued) { if (!start(1)) { o.finished = true; break; } continue; }
            s.phase = MeleePhase::Idle; s.t = 0.0f; s.chain = 0; o.finished = true;
            break;
        } else break;
    }
    return o;
}

// Closest points of two segments (Ericson, Real-Time Collision Detection 5.1.9).
float Melee_SegmentDistance(Vector3 p0, Vector3 p1, Vector3 q0, Vector3 q1, Vector3* onP) {
    const Vector3 d1 = Vector3Subtract(p1, p0), d2 = Vector3Subtract(q1, q0), r = Vector3Subtract(p0, q0);
    const float a = Vector3DotProduct(d1, d1), e = Vector3DotProduct(d2, d2), f = Vector3DotProduct(d2, r);
    float s = 0.0f, t = 0.0f;
    if (a <= 1e-9f && e <= 1e-9f) { s = t = 0.0f; }
    else if (a <= 1e-9f) { s = 0.0f; t = std::clamp(f / e, 0.0f, 1.0f); }
    else {
        const float c = Vector3DotProduct(d1, r);
        if (e <= 1e-9f) { t = 0.0f; s = std::clamp(-c / a, 0.0f, 1.0f); }
        else {
            const float b = Vector3DotProduct(d1, d2), den = a * e - b * b;
            s = den > 1e-9f ? std::clamp((b * f - c * e) / den, 0.0f, 1.0f) : 0.0f;
            t = (b * s + f) / e;
            if (t < 0.0f) { t = 0.0f; s = std::clamp(-c / a, 0.0f, 1.0f); }
            else if (t > 1.0f) { t = 1.0f; s = std::clamp((b - c) / a, 0.0f, 1.0f); }
        }
    }
    const Vector3 cp = Vector3Add(p0, Vector3Scale(d1, s)), cq = Vector3Add(q0, Vector3Scale(d2, t));
    if (onP) *onP = cp;
    return Vector3Distance(cp, cq);
}

bool Melee_SweepCapsule(Vector3 eye, Vector3 forward, Vector3 up, float reach, float a0, float a1,
                        Vector3 q0, Vector3 q1, float r, Vector3* contact, float* dist) {
    Vector3 right = Vector3CrossProduct(forward, up);
    if (Vector3Length(right) < 1e-5f) return false;
    right = Vector3Normalize(right);
    const int n = std::max(2, (int)ceilf(fabsf(a1 - a0) / (kSweepStepDeg * DEG2RAD)) + 1);
    bool hit = false;
    float best = 1e9f;
    for (int i = 0; i < n; ++i) {
        const float a = a0 + (a1 - a0) * (float)i / (float)(n - 1);
        const Vector3 dir = Vector3Normalize(Vector3Add(Vector3Scale(forward, cosf(a)), Vector3Scale(right, sinf(a))));
        const Vector3 p0 = Vector3Add(eye, Vector3Scale(dir, kBladeStart)), p1 = Vector3Add(eye, Vector3Scale(dir, reach));
        Vector3 on;
        if (Melee_SegmentDistance(p0, p1, q0, q1, &on) > r) continue;
        const float d = Vector3Distance(eye, on);
        if (d < best) { best = d; hit = true; if (contact) *contact = on; }
    }
    if (hit && dist) *dist = best;
    return hit;
}

Vector3 Melee_SoftTurn(Vector3 forward, Vector3 up, Vector3 toTarget, float dt) {
    if (Vector3Length(toTarget) < 1e-4f || dt <= 0.0f) return forward;
    const float k = 1.0f - expf(-dt / kLockTurnTime);
    const Vector3 t = Vector3Normalize(toTarget);
    const Vector3 f = Vector3Normalize(Vector3Lerp(forward, t, k));
    return fabsf(Vector3DotProduct(f, up)) < 0.985f ? f : forward; // the look's pitch clamp
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
namespace {
constexpr float kDt = 1.0f / 60.0f;
// Steps until `pred` holds (at most `max`); the seconds it took.
template <class P> float RunUntil(MeleeState& s, const WeaponSpec& w, MeleeInput in, P pred, int max = 600) {
    for (int i = 1; i <= max; ++i) { Melee_Step(s, w, in, kDt); in.pressed = false; if (pred(s)) return i * kDt; }
    return -1.0f;
}
}

TEST(Melee, LightTimingsFollowTheTable) {
    const WeaponSpec& w = Weapon_Spec(WeaponClass::Sword);
    MeleeState s; MeleeInput in; in.pressed = true; in.held = true;
    const MeleeStep first = Melee_Step(s, w, in, kDt);
    EXPECT_TRUE(first.started); EXPECT_FLOAT_EQ(first.cost, w.stamina);
    in.pressed = false; in.held = false; // a tap
    const float toHit = kDt + RunUntil(s, w, in, [](const MeleeState& m) { return m.phase == MeleePhase::Hit; });
    EXPECT_NEAR(toHit, w.windUp, kDt + 1e-4f);
    EXPECT_FALSE(s.heavy);
    const float rest = RunUntil(s, w, in, [](const MeleeState& m) { return m.phase == MeleePhase::Idle; });
    EXPECT_NEAR(toHit + rest, w.windUp + w.hit + w.recovery, kDt + 1e-4f);
    EXPECT_EQ(s.swings, 1);
}

TEST(Melee, HoldingThroughTheWindUpMakesAHeavy) {
    const WeaponSpec& w = Weapon_Spec(WeaponClass::Tools);
    MeleeState s; MeleeInput in; in.pressed = true; in.held = true;
    float cost = 0.0f, t = 0.0f; bool heavy = false;
    for (int i = 0; i < 120 && s.phase != MeleePhase::Hit; ++i) {
        const MeleeStep o = Melee_Step(s, w, in, kDt); in.pressed = false; cost += o.cost; t += kDt; heavy |= o.becameHeavy;
    }
    EXPECT_TRUE(heavy); EXPECT_TRUE(s.heavy);
    EXPECT_NEAR(t, w.windUp * MeleeTune::kHeavyWindUp, kDt + 1e-4f);
    EXPECT_NEAR(cost, w.stamina * MeleeTune::kHeavyStamina, 1e-4f);
    EXPECT_FLOAT_EQ(Melee_Damage(10.0f, s), 18.0f);
    EXPECT_FLOAT_EQ(Melee_Poise(s, w), w.poise * 2.0f);
    // Not enough stamina for the heavy part: it stays a light.
    MeleeState l; MeleeInput lo; lo.pressed = true; lo.held = true; lo.stamina = w.stamina + 1.0f;
    Melee_Step(l, w, lo, kDt); lo.pressed = false; lo.stamina = 1.0f; // the swing paid: 1 left
    RunUntil(l, w, lo, [](const MeleeState& m) { return m.phase == MeleePhase::Hit; });
    EXPECT_FALSE(l.heavy);
}

TEST(Melee, NoHeavyFlagStopsTheGrowthIntoAHeavy) { // (#3433)
    const WeaponSpec& w = Weapon_Spec(WeaponClass::Tools);
    MeleeState s; MeleeInput in; in.pressed = true; in.held = true; in.noHeavy = true;
    float t = 0.0f; bool heavy = false;
    for (int i = 0; i < 120 && s.phase != MeleePhase::Hit; ++i) {
        const MeleeStep o = Melee_Step(s, w, in, kDt); in.pressed = false; t += kDt; heavy |= o.becameHeavy;
    }
    EXPECT_FALSE(heavy); // no becameHeavy
    EXPECT_FALSE(s.heavy);
    EXPECT_EQ(s.heavies, 0);
    EXPECT_NEAR(t, w.windUp, kDt + 1e-4f); // the light wind-up, not the grown heavy one
}

TEST(Melee, TwoLightsChainButNotThree) {
    const WeaponSpec& w = Weapon_Spec(WeaponClass::Knife);
    MeleeState s; MeleeInput in; in.pressed = true;
    Melee_Step(s, w, in, kDt);
    in.pressed = false;
    RunUntil(s, w, in, [](const MeleeState& m) { return m.phase == MeleePhase::Hit; });
    in.pressed = true; Melee_Step(s, w, in, kDt); in.pressed = false; // pressed in the hit window: queued
    EXPECT_TRUE(s.queued);
    RunUntil(s, w, in, [](const MeleeState& m) { return m.phase == MeleePhase::Recovery; });
    const float toSecond = RunUntil(s, w, in, [](const MeleeState& m) { return m.phase == MeleePhase::WindUp; });
    EXPECT_NEAR(toSecond, MeleeTune::kChainAt * w.recovery, kDt + 1e-4f);
    EXPECT_EQ(s.chain, 1);
    EXPECT_FLOAT_EQ(Melee_SweepAngle(s, w, 0.0f), -Melee_SweepAngle(MeleeState{}, w, 0.0f)); // swings back
    RunUntil(s, w, in, [](const MeleeState& m) { return m.phase == MeleePhase::Hit; });
    in.pressed = true; Melee_Step(s, w, in, kDt); in.pressed = false; // a third press: no chain
    EXPECT_FALSE(s.queued);
    RunUntil(s, w, in, [](const MeleeState& m) { return m.phase == MeleePhase::Idle; });
    EXPECT_EQ(s.swings, 2);
}

TEST(Melee, CancelsAndHyperArmour) {
    const WeaponSpec& w = Weapon_Spec(WeaponClass::Axe);
    MeleeInput press; press.pressed = true;
    { MeleeState s; Melee_Step(s, w, press, kDt); MeleeInput b; b.block = true; EXPECT_TRUE(Melee_Step(s, w, b, kDt).cancelled); }
    { MeleeState s; Melee_Step(s, w, press, kDt); MeleeInput n;
      RunUntil(s, w, n, [&](const MeleeState& m) { return m.t > 0.6f * w.windUp; });
      MeleeInput b; b.block = true; EXPECT_FALSE(Melee_Step(s, w, b, kDt).cancelled); }           // too late: committed
    { MeleeState s; Melee_Step(s, w, press, kDt); MeleeInput sh; sh.interrupted = true;
      EXPECT_TRUE(Melee_Step(s, w, sh, kDt).cancelled); }                                           // a shock stops a light
    { MeleeState s; MeleeInput h = press; h.held = true; Melee_Step(s, w, h, kDt); h.pressed = false;
      RunUntil(s, w, h, [](const MeleeState& m) { return m.heavy; });
      MeleeInput sh; sh.held = true; sh.interrupted = true;
      EXPECT_TRUE(Melee_HyperArmour(s, w)); EXPECT_FALSE(Melee_Step(s, w, sh, kDt).cancelled); }    // not a heavy
    { const WeaponSpec& two = Weapon_Spec(WeaponClass::TwoHanded); MeleeState s; Melee_Step(s, two, press, kDt);
      MeleeInput sh; sh.interrupted = true; EXPECT_FALSE(Melee_Step(s, two, sh, kDt).cancelled); }   // nor a two-hander
    // A dodge cancels only the last third of the recovery.
    MeleeState s; Melee_Step(s, w, press, kDt); MeleeInput n;
    RunUntil(s, w, n, [](const MeleeState& m) { return m.phase == MeleePhase::Recovery; });
    MeleeInput d; d.dodge = true;
    EXPECT_FALSE(Melee_Step(s, w, d, kDt).cancelled);
    RunUntil(s, w, n, [&](const MeleeState& m) { return m.t >= 0.7f * w.recovery; });
    EXPECT_TRUE(Melee_Step(s, w, d, kDt).cancelled);
    EXPECT_EQ(s.phase, MeleePhase::Idle);
}

TEST(Melee, TooTiredToSwing) {
    const WeaponSpec& w = Weapon_Spec(WeaponClass::Mace);
    MeleeState s; MeleeInput in; in.pressed = true; in.stamina = w.stamina - 1.0f;
    const MeleeStep o = Melee_Step(s, w, in, kDt);
    EXPECT_TRUE(o.tired); EXPECT_FALSE(o.started); EXPECT_EQ(s.phase, MeleePhase::Idle);
}

TEST(Melee, SweepFindsCapsulesInTheArcAndReach) {
    const Vector3 eye{ 0, 1.6f, 0 }, fwd{ 0, 0, 1 }, up{ 0, 1, 0 };
    const float half = 35.0f * DEG2RAD;
    auto capsuleAt = [&](float deg, float d, Vector3& q0, Vector3& q1) { // an upright capsule d m away at deg (+ right)
        const Vector3 right = Vector3Normalize(Vector3CrossProduct(fwd, up));
        const Vector3 c = Vector3Add(eye, Vector3Add(Vector3Scale(fwd, d * cosf(deg * DEG2RAD)), Vector3Scale(right, d * sinf(deg * DEG2RAD))));
        q0 = { c.x, 0.4f, c.z }; q1 = { c.x, 1.6f, c.z };
    };
    Vector3 q0, q1; float dist = 0.0f;
    capsuleAt(30.0f, 1.2f, q0, q1);
    EXPECT_TRUE(Melee_SweepCapsule(eye, fwd, up, 1.6f, half, -half, q0, q1, 0.3f, nullptr, &dist));
    EXPECT_NEAR(dist, 1.2f, 0.1f); // the blade crosses its axis
    EXPECT_FALSE(Melee_SweepCapsule(eye, fwd, up, 1.6f, 0.0f, -half, q0, q1, 0.05f));             // the left half misses it
    capsuleAt(-60.0f, 1.2f, q0, q1);
    EXPECT_FALSE(Melee_SweepCapsule(eye, fwd, up, 1.6f, half, -half, q0, q1, 0.3f));             // outside the arc
    capsuleAt(0.0f, 2.5f, q0, q1);
    EXPECT_FALSE(Melee_SweepCapsule(eye, fwd, up, 1.6f, half, -half, q0, q1, 0.3f));             // out of reach
    EXPECT_TRUE(Melee_SweepCapsule(eye, fwd, up, 2.8f, half, -half, q0, q1, 0.3f));              // a spear's reach
}

TEST(Melee, WeaponClasses) {
    EXPECT_EQ(Weapon_ClassOf(""), WeaponClass::Tools);
    EXPECT_EQ(Weapon_ClassOf("iron_pickaxe"), WeaponClass::Tools);
    EXPECT_EQ(Weapon_TypeOf("iron_pickaxe"), DamageType::Pierce);
    EXPECT_EQ(Weapon_ClassOf("stone_axe"), WeaponClass::Axe);
    EXPECT_EQ(Weapon_ClassOf("steel_greatsword"), WeaponClass::TwoHanded);
    EXPECT_EQ(Weapon_ClassOf("bronze_sword"), WeaponClass::Sword);
    EXPECT_EQ(Weapon_ClassOf("flint_knife"), WeaponClass::Knife);
    EXPECT_EQ(Weapon_ClassOf("war_hammer"), WeaponClass::Mace);
    EXPECT_EQ(Weapon_ClassOf("wooden_spear"), WeaponClass::Spear);
    // (#1219) the composed classes
    EXPECT_EQ(Weapon_ClassOf("weapon_knife"), WeaponClass::Knife);
    EXPECT_EQ(Weapon_ClassOf("weapon_sword"), WeaponClass::Sword);
    EXPECT_EQ(Weapon_ClassOf("weapon_greatsword"), WeaponClass::TwoHanded);
    EXPECT_EQ(Weapon_ClassOf("weapon_mace"), WeaponClass::Mace);
    EXPECT_EQ(Weapon_ClassOf("weapon_spear"), WeaponClass::Spear);
    EXPECT_EQ(Weapon_ClassOf("tool_axe"), WeaponClass::Axe);
    EXPECT_EQ(Weapon_ClassOf("tool_pickaxe"), WeaponClass::Tools);
}

TEST(Melee, HitMassBudgetLightHeadStopsHeavyCarries) { // (#3684)
    ASSERT_TRUE(Composed_Load());
    EXPECT_LT(Weapon_HeadMass("weapon_sword", Composed_MakeData("wood")), Weapon_HeadMass("weapon_sword", Composed_MakeData("tungsten")));
    MeleeState light; Melee_ResetHitBudget(light, Weapon_HeadMass("weapon_sword", Composed_MakeData("wood")), false);
    int lightHits = 0; for (int i = 0; i < 3; ++i) if (Melee_SpendHitBudget(light, 30.0f)) ++lightHits;
    EXPECT_EQ(lightHits, 1) << "a light head stops in the first big target";
    MeleeState heavy; Melee_ResetHitBudget(heavy, Weapon_HeadMass("weapon_sword", Composed_MakeData("tungsten")), false);
    int heavyHits = 0; for (int i = 0; i < 3; ++i) if (Melee_SpendHitBudget(heavy, 30.0f)) ++heavyHits;
    EXPECT_EQ(heavyHits, 3) << "a heavy head carries through";
    EXPECT_GT(Melee_HitMassBudget(1.0f, true), Melee_HitMassBudget(1.0f, false)) << "a heavy swing carries more";
}
TEST(Melee, HitMassBudgetFirstHitAlwaysLands) { // (#3684)
    MeleeState s; Melee_ResetHitBudget(s, 0.28f, false); // budget 5.6 kg, under the 30 kg target
    EXPECT_TRUE(Melee_SpendHitBudget(s, 30.0f)) << "the first target always lands";
    EXPECT_FALSE(Melee_SpendHitBudget(s, 1.0f)) << "the budget is spent";
    EXPECT_FALSE(Melee_SpendHitBudget(s, 0.0f));
}
TEST(Melee, AHeavierHeadSwingsSlower) { // (#1219)
    ASSERT_TRUE(Composed_Load());
    EXPECT_FLOAT_EQ(Weapon_TimeScale("weapon_sword", Composed_MakeData("iron")), 1.0f) << "iron is the reference";
    EXPECT_FLOAT_EQ(Weapon_TimeScale("stone_pickaxe", ""), 1.0f) << "not composed";
    const float bronze = Weapon_TimeScale("weapon_sword", Composed_MakeData("bronze")), titanium = Weapon_TimeScale("weapon_sword", Composed_MakeData("titanium"));
    const float stone = Weapon_TimeScale("weapon_sword", Composed_MakeData("stone"));
    EXPECT_GT(bronze, 1.0f) << "bronze is denser than iron";
    EXPECT_LT(titanium, 1.0f) << "titanium is light";
    EXPECT_GE(stone, 0.85f) << "clamped";
    EXPECT_LE(bronze, 1.2f);
    const WeaponSpec base = Weapon_Spec(WeaponClass::Sword), b = Weapon_SpecOf("weapon_sword", Composed_MakeData("bronze"));
    EXPECT_FLOAT_EQ(b.windUp, base.windUp * bronze);
    EXPECT_FLOAT_EQ(b.recovery, base.recovery * bronze);
    EXPECT_FLOAT_EQ(b.reach, base.reach) << "reach stays the class's";
    EXPECT_FLOAT_EQ(Weapon_SpecOf("", "").windUp, Weapon_Spec(WeaponClass::Tools).windUp) << "hands as before";
}

TEST(Melee, SetGemsAddTheirEffects) { // (#1219)
    ASSERT_TRUE(Composed_Load());
    const std::string steel = Composed_MakeData("steel"); // two sockets
    EXPECT_EQ(Composed_Stats("weapon_sword", steel).sockets, 2);
    const std::string two = ItemData::Set(steel, "j", "ruby,quartz");
    const GemEffect g = Weapon_GemEffect("weapon_sword", two);
    EXPECT_EQ(g.status, StatusKind::Burn);
    EXPECT_FLOAT_EQ(g.poiseScale, 1.5f);
    EXPECT_EQ(Weapon_GemEffect("weapon_sword", ItemData::Set(steel, "j", "sapphire,amethyst")).status, StatusKind::Chill) << "the first elemental gem";
    EXPECT_EQ(Weapon_GemEffect("weapon_sword", steel).status, StatusKind::None) << "no gems";
    // No more gems than sockets: bronze has one; an unknown gem is ignored.
    const ComposedStats b = Composed_Stats("weapon_sword", ItemData::Set(Composed_MakeData("bronze"), "j", "ruby,sapphire"));
    ASSERT_EQ(b.gems.size(), 1u);
    EXPECT_EQ(b.gems[0], "ruby");
    EXPECT_TRUE(Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "topaz")).gems.empty());
    // An emerald: +25% durability; the tooltip lists the gems.
    const int plain = Composed_Stats("weapon_sword", steel).durability;
    EXPECT_EQ(Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "emerald")).durability, (int)std::lround(plain * 1.25f));
    const std::string t = Composed_PartsText("weapon_sword", two);
    EXPECT_NE(t.find("Sockets 2/2"), std::string::npos) << t;
    EXPECT_NE(t.find("Ruby (burns)"), std::string::npos) << t;
}

TEST(Melee, AGemSetsInAFreeSocketOnly) { // (#1219)
    ASSERT_TRUE(Composed_Load());
    const std::string bronze = Composed_MakeData("bronze"); // one socket
    const std::string one = Composed_SetGem("weapon_sword", bronze, "ruby");
    EXPECT_EQ(ItemData::Get(one, "j"), "ruby");
    EXPECT_EQ(Composed_SetGem("weapon_sword", one, "sapphire"), "") << "its one socket is taken";
    EXPECT_EQ(Composed_SetGem("weapon_sword", bronze, "stone"), "") << "not a gem";
    EXPECT_EQ(Composed_SetGem("weapon_sword", Composed_MakeData("iron"), "ruby"), "") << "iron has no socket";
    EXPECT_EQ(Composed_SetGem("stone", bronze, "ruby"), "") << "not a composed class";
    const std::string steel = Composed_SetGem("weapon_sword", Composed_SetGem("weapon_sword", Composed_MakeData("steel"), "quartz"), "emerald");
    EXPECT_EQ(ItemData::Get(steel, "j"), "quartz,emerald") << "two sockets, in order";
    EXPECT_EQ(ItemData::Get(Composed_SetGem("weapon_sword", ItemData::Set(Composed_MakeData("steel"), "j", "junk"), "ruby"), "j"), "ruby") << "junk in j= is dropped";
}

// (#2232) Every gem in gems.txt sockets and changes its stat; the old five keep their #1219 numbers and labels.
TEST(Melee, EveryGemSocketsAndChangesAStat) {
    ASSERT_TRUE(Composed_Load());
    const char* gems[8] = { "quartz", "amethyst", "ruby", "sapphire", "emerald", "peridot", "obsidian", "diamond" };
    const std::string steel = Composed_MakeData("steel"); // two sockets
    const ComposedStats plain = Composed_Stats("weapon_sword", steel);
    const GemEffect plainG = Weapon_GemEffect("weapon_sword", steel);
    for (const char* g : gems) {
        const std::string s = Composed_SetGem("weapon_sword", steel, g);
        ASSERT_FALSE(s.empty()) << g << " sockets";
        EXPECT_EQ(ItemData::Get(s, "j"), g);
        const ComposedStats w = Composed_Stats("weapon_sword", s);
        const GemEffect ge = Weapon_GemEffect("weapon_sword", s);
        EXPECT_TRUE(w.durability != plain.durability || w.damage != plain.damage || ge.status != plainG.status || ge.poiseScale != plainG.poiseScale) << g << " changes no stat";
    }
    // The old five: ruby burns, sapphire chills, amethyst shocks, quartz x1.5 poise, emerald x1.25 durability.
    EXPECT_EQ(Weapon_GemEffect("weapon_sword", ItemData::Set(steel, "j", "ruby")).status, StatusKind::Burn);
    EXPECT_EQ(Weapon_GemEffect("weapon_sword", ItemData::Set(steel, "j", "sapphire")).status, StatusKind::Chill);
    EXPECT_EQ(Weapon_GemEffect("weapon_sword", ItemData::Set(steel, "j", "amethyst")).status, StatusKind::Shock);
    EXPECT_FLOAT_EQ(Weapon_GemEffect("weapon_sword", ItemData::Set(steel, "j", "quartz")).poiseScale, 1.5f);
    EXPECT_EQ(Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "emerald")).durability, (int)std::lround(plain.durability * 1.25f));
    EXPECT_EQ(Composed_GemText("ruby"), "Ruby (burns)");
    EXPECT_EQ(Composed_GemText("sapphire"), "Sapphire (chills)");
    EXPECT_EQ(Composed_GemText("emerald"), "Emerald (+25% durability)");
    EXPECT_EQ(Composed_GemText("amethyst"), "Amethyst (shocks)");
    EXPECT_EQ(Composed_GemText("quartz"), "Quartz (+50% poise damage)");
    // The new three (GUESS effects): peridot poisons; obsidian bleeds, x1.15 damage, x0.85 durability; diamond x1.5 durability.
    EXPECT_EQ(Weapon_GemEffect("weapon_sword", ItemData::Set(steel, "j", "peridot")).status, StatusKind::Poison);
    EXPECT_EQ(Weapon_GemEffect("weapon_sword", ItemData::Set(steel, "j", "obsidian")).status, StatusKind::Bleed);
    EXPECT_NEAR(Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "obsidian")).damage, plain.damage * 1.15f, 1e-3f);
    EXPECT_EQ(Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "obsidian")).durability, (int)std::lround(plain.durability * 0.85f));
    EXPECT_EQ(Composed_Stats("weapon_sword", ItemData::Set(steel, "j", "diamond")).durability, (int)std::lround(plain.durability * 1.5f));
}

TEST(Melee, TheServersHitEventCarriesHeavyAndFromBehind) { // (#1509)
    ASSERT_TRUE(Composed_Load());
    const std::string d = Composed_MakeData("bronze");
    const DamageEvent light = Weapon_HitEvent("weapon_sword", d), heavy = Weapon_HitEvent("weapon_sword", d, true, true);
    EXPECT_FLOAT_EQ(light.amount, 9.0f);
    EXPECT_FALSE(light.heavy);
    EXPECT_FLOAT_EQ(heavy.amount, 9.0f * MeleeTune::kHeavyDamage) << "as a local heavy (Melee_Damage)";
    EXPECT_FLOAT_EQ(heavy.poise, light.poise * MeleeTune::kHeavyPoise);
    EXPECT_TRUE(heavy.heavy);
    EXPECT_TRUE(heavy.fromBehind);
    EXPECT_EQ(heavy.type, DamageType::Slash) << "a heavy slash (or one from behind) bleeds: Status_FromHit reads the flags";
}

TEST(Melee, ComposedDamageComesFromTheHead) { // (#1219)
    ASSERT_TRUE(Composed_Load());
    EXPECT_FLOAT_EQ(Weapon_BaseDamage("", ""), 2.0f) << "hands";
    EXPECT_FLOAT_EQ(Weapon_BaseDamage("weapon_sword", Composed_MakeData("bronze")), 9.0f);  // 3 + 3 x 2.0
    EXPECT_FLOAT_EQ(Weapon_BaseDamage("weapon_sword", Composed_MakeData("steel")), 12.0f);  // 3 + 3 x 3.0
    EXPECT_FLOAT_EQ(Weapon_BaseDamage("weapon_knife", Composed_MakeData("flint")), 6.6f);   // 3 + 3 x 1.2
    EXPECT_FLOAT_EQ(Weapon_BaseDamage("tool_pickaxe", Composed_MakeData("stone")), 6.0f) << "the same as an old stone pickaxe (3 + 3 x tier 1)";
    EXPECT_NEAR(Weapon_BaseDamage("weapon_sword", Composed_MakeData("steel", {}, {}, 110)), 13.2f, 1e-4f) << "quality";
}

TEST(Melee, SoftTurnClosesOnTheTarget) {
    const Vector3 up{ 0, 1, 0 }, to{ 1, 0, 0 };
    Vector3 f{ 0, 0, 1 };
    for (int i = 0; i < 60; ++i) f = Melee_SoftTurn(f, up, to, kDt); // a second
    EXPECT_GT(Vector3DotProduct(f, to), 0.99f);
}

TEST(Melee, AtkSpeedShortensTheSwing) { // (#3351)
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string id = "weapon_sword";
    const std::string r = ItemData::Set(ItemData::Set(sword, "r", "2"), "a", "atk_speed:50");
    EXPECT_NEAR(Weapon_TimeScale(id, r), Weapon_TimeScale(id, sword) / 1.05f, 1e-4f);
    EXPECT_NEAR(Weapon_SpecOf(id, r).windUp, Weapon_SpecOf(id, sword).windUp / 1.05f, 1e-4f);
}

TEST(Melee, PoiseAffixScalesTheHit) { // (#3351)
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string id = "weapon_sword";
    const std::string r = ItemData::Set(ItemData::Set(sword, "r", "2"), "a", "poise_dmg:150");
    EXPECT_NEAR(Weapon_GemEffect(id, r).poiseScale, 1.15f, 1e-4f);
    EXPECT_NEAR(Weapon_HitEvent(id, r).poise, Weapon_HitEvent(id, sword).poise * 1.15f, 1e-3f);
    EXPECT_NEAR(Weapon_GemEffect(id, ItemData::Set(r, "j", "quartz")).poiseScale, 1.5f * 1.15f, 1e-4f);
}

TEST(Melee, AddedElementAffixIsTheSecondComponent) { // (#3368)
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string id = "weapon_sword";
    const std::string rare = ItemData::Set(sword, "r", "2");
    const std::string heat = ItemData::Set(rare, "a", "add_heat:2000");
    EXPECT_NEAR(Weapon_HitEvent(id, heat).extraAmount, 2.0f, 1e-4f);
    EXPECT_EQ(Weapon_HitEvent(id, heat).extraType, DamageType::Heat);
    EXPECT_FLOAT_EQ(Weapon_HitEvent(id, heat).amount, Weapon_HitEvent(id, sword).amount);
    EXPECT_EQ(Weapon_HitEvent(id, heat).type, DamageType::Slash);
    const std::string cold = ItemData::Set(rare, "a", "add_cold:1500");
    EXPECT_NEAR(Weapon_HitEvent(id, cold).extraAmount, 1.5f, 1e-4f);
    EXPECT_EQ(Weapon_HitEvent(id, cold).extraType, DamageType::Cold);
    const std::string energy = ItemData::Set(rare, "a", "add_energy:1000");
    EXPECT_NEAR(Weapon_HitEvent(id, energy).extraAmount, 1.0f, 1e-4f);
    EXPECT_EQ(Weapon_HitEvent(id, energy).extraType, DamageType::Energy);
    EXPECT_FLOAT_EQ(Weapon_HitEvent(id, sword).extraAmount, 0.0f);
    EXPECT_FLOAT_EQ(Weapon_HitEvent(id, rare).extraAmount, 0.0f);
    EXPECT_NEAR(Weapon_HitEvent(id, heat, true).extraAmount, 2.0f * MeleeTune::kHeavyDamage, 1e-3f);
}

TEST(Melee, AddedElementOnALauncherCopy) { // (#3386)
    ASSERT_TRUE(Composed_Load());
    const std::string cold = ItemData::Set(ItemData::Set("", "r", "2"), "a", "add_cold:2000");
    const AddedDamage bow = Weapon_AddedDamage("weapon_bow", cold);
    EXPECT_NEAR(bow.amount, 2.0f, 1e-4f);
    EXPECT_EQ(bow.type, DamageType::Cold);
    EXPECT_NEAR(Weapon_AddedDamage("weapon_sling", cold).amount, 2.0f, 1e-4f);
    EXPECT_FLOAT_EQ(Weapon_AddedDamage("weapon_bow", "").amount, 0.0f) << "a plain bow adds nothing";
    EXPECT_FLOAT_EQ(Weapon_AddedDamage("stick_not_a_weapon", cold).amount, 0.0f) << "not a launcher, not composed";
}

TEST(Melee, StaminaScale) { // (#3351)
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string id = "weapon_sword";
    EXPECT_FLOAT_EQ(Weapon_StaminaScale(id, sword), 1.0f) << "no affix";
    EXPECT_NEAR(Weapon_StaminaScale(id, ItemData::Set(ItemData::Set(sword, "r", "2"), "a", "stamina_cost:50")), 0.95f, 1e-4f);
    EXPECT_NEAR(Weapon_StaminaScale(id, ItemData::Set(ItemData::Set(sword, "r", "2"), "a", "stamina_cost:900")), 0.802f, 1e-3f)
        << "read-clamped to 1.1 x the table's top (0.18), so 1 - 0.198";
    EXPECT_FLOAT_EQ(Weapon_StaminaScale("iron_pickaxe", ""), 1.0f) << "not composed";
}

TEST(Melee, DamageAffixReachesTheHitEvent) { // (#3351)
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string id = "weapon_sword";
    const std::string r = ItemData::Set(ItemData::Set(sword, "r", "2"), "a", "dmg_pct:100");
    EXPECT_NEAR(Weapon_BaseDamage(id, r), 9.0f * 1.1f, 1e-3f);
    EXPECT_NEAR(Weapon_HitEvent(id, r).amount, 9.9f, 1e-3f);
    EXPECT_NEAR(Weapon_HitEvent(id, ItemData::Set(r, "w", "99999")).amount, 9.0f, 1e-3f) << "worn out: the affixes switch off";
}

TEST(Melee, CritKnifeHasABaseChance) { // (#3356)
    ASSERT_TRUE(Composed_Load());
    EXPECT_NEAR(Weapon_CritStats("weapon_knife", Composed_MakeData("flint")).chance, kKnifeBaseCrit, 1e-6f);
    EXPECT_FLOAT_EQ(Weapon_CritStats("weapon_sword", Composed_MakeData("flint")).chance, 0.0f) << "only knives have the base crit";
}

TEST(Melee, CritAffixesAddToTheChanceAndDamage) { // (#3356)
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string crit = ItemData::Set(sword, "a", "crit_chance:50000,crit_dmg:50000"); // both clamp at their tier max
    const CritStats s = Weapon_CritStats("weapon_sword", crit);
    EXPECT_GT(s.chance, 0.05f);
    EXPECT_GT(s.bonus, 0.2f);
}

TEST(Melee, CritHitEventMultipliesBothComponents) { // (#3356)
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string id = "weapon_sword";
    const std::string crit = ItemData::Set(sword, "a", "crit_chance:50000,crit_dmg:50000,add_heat:2000");
    const std::string plain = ItemData::Set(sword, "a", "add_heat:2000");
    const CritStats s = Weapon_CritStats(id, crit);
    Crit_Seed(1);
    DamageEvent hit; bool found = false;
    for (int i = 0; i < 400 && !found; ++i) { hit = Weapon_HitEvent(id, crit); found = hit.crit; }
    ASSERT_TRUE(found) << "no crit in 400 hits";
    const DamageEvent base = Weapon_HitEvent(id, plain);
    EXPECT_NEAR(hit.amount / base.amount, kCritBaseMultiplier + s.bonus, 1e-3f);
    EXPECT_NEAR(hit.extraAmount / base.extraAmount, kCritBaseMultiplier + s.bonus, 1e-3f);
}

TEST(Melee, CritNoneWithoutChance) { // (#3356)
    ASSERT_TRUE(Composed_Load());
    const std::string sword = Composed_MakeData("bronze");
    const std::string id = "weapon_sword";
    bool any = false;
    for (int i = 0; i < 200; ++i) any |= Weapon_HitEvent(id, sword).crit;
    EXPECT_FALSE(any) << "no crit_chance: nothing rolls";
    EXPECT_FLOAT_EQ(Weapon_HitEvent(id, sword).amount, Weapon_BaseDamage(id, sword));
}

TEST(Melee, CritSameSeedSameHits) { // (#3356)
    ASSERT_TRUE(Composed_Load());
    const std::string id = "weapon_knife", data = Composed_MakeData("flint");
    std::vector<bool> a, b;
    Crit_Seed(9);
    for (int i = 0; i < 100; ++i) a.push_back(Weapon_HitEvent(id, data).crit);
    Crit_Seed(9);
    for (int i = 0; i < 100; ++i) b.push_back(Weapon_HitEvent(id, data).crit);
    EXPECT_EQ(a, b) << "the shared generator repeats for a given seed";
}
#endif

#include "spellcast.h"

#include "burden.h"
#include "mana.h"

#include <algorithm>
#include <cmath>

float Cast_PoolCost(const Spell& sp, int kindUsed, float burden) {
    const int tenths = Spell_CostTenths(sp, kindUsed);
    if (tenths < 0) return -1.0f;
    return (float)tenths / 10.0f * Burden_CostFactor(burden);
}

namespace {
// Void and Rot effects are strong acts: they leave burden directly (the doc section 6).
bool HasDirectBurden(const Spell& sp) {
    const int voidKind = Mana_Find("void"), rotKind = Mana_Find("rot");
    const auto& table = Spells_Effects();
    for (int e : sp.effects) {
        if (e < 0 || e >= (int)table.size()) continue;
        const int k = table[e].kind;
        if (k >= 0 && (k == voidKind || k == rotKind)) return true;
    }
    return false;
}
}

CastResult Cast_Attempt(MagicPlayerState& s, const Spell& sp, int kindUsed, float roll) {
    CastResult r;
    const float cost = Cast_PoolCost(sp, kindUsed, s.burden);
    if (cost < 0.0f) return r;  // Refused
    if (cost > MagicSight_Available(s)) { r.outcome = CastOutcome::NoMana; return r; }

    const int parts = Spell_Parts(sp);
    const bool misfire = roll < Burden_MisfireChance(s.burden, parts);
    r.outcome = misfire ? CastOutcome::Fizzled : CastOutcome::Cast;
    r.spent = misfire ? 0.5f * cost : cost;
    s.pool = std::max(0.0f, s.pool - r.spent);

    if (HasDirectBurden(sp)) Burden_Add(s, kCastDirectBurden);
    if (parts >= kBigSpellParts) r.backlash = Strain_Add(s, r.spent * kCastStrainPerUnit);
    return r;
}

CastResult Cast_AttemptStep(MagicPlayerState& s, const PlanStep& step, int priceTenths, float roll) {
    CastResult r;
    if (priceTenths <= 0) return r;  // Refused
    r.costFactor = Burden_CostFactor(s.burden);
    const float cost = std::floor((float)priceTenths / 10.0f * r.costFactor * 10.0f + 0.5f) / 10.0f;
    if (cost > MagicSight_Available(s)) { r.outcome = CastOutcome::NoMana; return r; }

    const bool misfire = roll < Burden_MisfireChance(s.burden, step.casts);
    r.outcome = misfire ? CastOutcome::Fizzled : CastOutcome::Cast;
    r.spent = misfire ? 0.5f * cost : cost;
    s.pool = std::max(0.0f, s.pool - r.spent);

    if (step.burdenNodes > 0) Burden_Add(s, std::min(5.0f, kCastDirectBurden * (float)step.burdenNodes));
    if (step.big) r.backlash = Strain_Add(s, r.spent * kCastStrainPerUnit) || r.backlash;
    if (step.dissonancePairs > 0) r.backlash = Strain_Add(s, kCastDissonanceStrain * (float)step.dissonancePairs) || r.backlash;
    return r;
}

float Cast_RefundStep(MagicPlayerState& s, int tenths, float costFactor, bool bigStep) {
    if (tenths <= 0) return 0.0f;
    const float refund = std::floor((float)tenths / 10.0f * costFactor * 10.0f + 0.5f) / 10.0f;
    s.pool = std::min(s.poolMax, s.pool + refund);
    if (bigStep) s.strain = std::max(0.0f, s.strain - refund * kCastStrainPerUnit);
    return refund;
}

bool Spell_Parse(const std::string& text, Spell& out) {
    Spell sp;
    auto split = [](const std::string& s, char sep) {
        std::vector<std::string> v;
        size_t a = 0;
        for (;;) {
            const size_t b = s.find(sep, a);
            v.push_back(s.substr(a, b == std::string::npos ? std::string::npos : b - a));
            if (b == std::string::npos) break;
            a = b + 1;
        }
        return v;
    };
    const std::vector<std::string> sections = split(text, ':');
    if (sections.empty() || sections.size() > 3) return false;
    sp.shape = Spells_FindShape(sections[0]);
    if (sp.shape < 0) return false;
    if (sections.size() > 1)
        for (const std::string& e : split(sections[1], '+')) {
            if (e.empty()) continue;
            const int i = Spells_FindEffect(e);
            if (i < 0) return false;
            sp.effects.push_back(i);
        }
    if (sections.size() > 2)
        for (const std::string& m : split(sections[2], '+')) {
            if (m.empty()) continue;
            const int i = Spells_FindModifier(m);
            if (i < 0) return false;
            sp.modifiers.push_back(i);
        }
    out = sp;
    return true;
}

float Cast_ReachMetres(const Spell& sp) {
    const auto& shapes = Spells_Shapes();
    if (sp.shape < 0 || sp.shape >= (int)shapes.size()) return 0.0f;
    const std::string& id = shapes[sp.shape].id;
    float reach = id == "touch" ? 3.0f : id == "projectile" ? 20.0f : 0.0f;
    const int range = Spells_FindModifier("range");
    for (int m : sp.modifiers) if (m == range) reach *= 1.5f;
    return reach;
}

float Cast_PowerFactor(const Spell& sp) {
    const int power = Spells_FindModifier("power");
    float f = 1.0f;
    for (int m : sp.modifiers) if (m == power) f *= kCastPowerFactor;
    return f;
}

float Cast_WindupSeconds(const Spell& sp) {
    return kCastWindupBase + kCastWindupPerPart * (float)std::max(0, Spell_Parts(sp) - 1);
}

void Windup_Start(CastWindup& w, const Spell& sp) {
    w.active = true;
    w.left = Cast_WindupSeconds(sp);
}

WindupStep Windup_Step(CastWindup& w, float dt, bool staggered) {
    if (!w.active) return WindupStep::Idle;
    if (staggered) { w.active = false; w.left = 0.0f; return WindupStep::Interrupted; }
    w.left -= dt;
    if (w.left > 0.0f) return WindupStep::Pending;
    w.active = false;
    w.left = 0.0f;
    return WindupStep::Ready;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1253 U3a): cost, refusals, misfires, strain, burden, the wind-up ----
#include <gtest/gtest.h>

namespace {
void LoadShipped() {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(Spells_Load());
}
Spell Make(const char* shape, std::vector<const char*> eff, std::vector<const char*> mod = {}) {
    Spell s; s.shape = Spells_FindShape(shape);
    for (const char* e : eff) s.effects.push_back(Spells_FindEffect(e));
    for (const char* m : mod) s.modifiers.push_back(Spells_FindModifier(m));
    return s;
}
}

TEST(SpellCast, CostIsTenthsTimesTheBurdenFactor) {
    LoadShipped();
    const int fire = Mana_Find("fire");
    const Spell touchBurn = Make("touch", { "burn" });
    EXPECT_FLOAT_EQ(Cast_PoolCost(touchBurn, fire, 0.0f), 8.0f);
    EXPECT_FLOAT_EQ(Cast_PoolCost(touchBurn, fire, 45.0f), 8.8f) << "Marked pays 10% more";
    EXPECT_FLOAT_EQ(Cast_PoolCost(touchBurn, Mana_Find("frost"), 0.0f), -1.0f);
}

TEST(SpellCast, RefusedAndNoManaSpendNothing) {
    LoadShipped();
    const int fire = Mana_Find("fire");
    MagicPlayerState s;
    EXPECT_EQ(Cast_Attempt(s, Spell{}, fire, 0.9f).outcome, CastOutcome::Refused);
    EXPECT_EQ(Cast_Attempt(s, Make("touch", { "burn" }), Mana_Find("frost"), 0.9f).outcome, CastOutcome::Refused);
    s.pool = 5.0f;
    const CastResult r = Cast_Attempt(s, Make("touch", { "burn" }), fire, 0.9f);
    EXPECT_EQ(r.outcome, CastOutcome::NoMana);
    EXPECT_FLOAT_EQ(s.pool, 5.0f);
}

TEST(SpellCast, MagicSightHoldsBackPartOfThePool) {
    LoadShipped();
    MagicPlayerState s;
    s.sight = true; s.shown = true;
    s.pool = 100.0f;
    s.pool = MagicSight_Reserved(s) + 7.0f;  // 7 free: the 8-unit spell can't be paid
    EXPECT_EQ(Cast_Attempt(s, Make("touch", { "burn" }), Mana_Find("fire"), 0.9f).outcome, CastOutcome::NoMana);
}

TEST(SpellCast, ACastTakesTheCostFromThePool) {
    LoadShipped();
    MagicPlayerState s;
    const CastResult r = Cast_Attempt(s, Make("touch", { "burn" }), Mana_Find("fire"), 0.9f);
    EXPECT_EQ(r.outcome, CastOutcome::Cast);
    EXPECT_FLOAT_EQ(r.spent, 8.0f);
    EXPECT_FLOAT_EQ(s.pool, 92.0f);
    EXPECT_FALSE(r.backlash);
    EXPECT_FLOAT_EQ(s.strain, 0.0f) << "small spells strain nothing";
}

TEST(SpellCast, BigSpellsMisfireAtFrayedAndFizzleForHalf) {
    LoadShipped();
    const Spell big = Make("projectile", { "burn", "light" }, { "power", "range" });  // 5 parts
    ASSERT_EQ(Spell_Parts(big), 5);
    MagicPlayerState s;
    s.burden = 70.0f;
    ASSERT_GT(Burden_MisfireChance(s.burden, 5), 0.0f);
    const float cost = Cast_PoolCost(big, Mana_Find("fire"), s.burden);
    const CastResult r = Cast_Attempt(s, big, Mana_Find("fire"), 0.0f);
    EXPECT_EQ(r.outcome, CastOutcome::Fizzled);
    EXPECT_FLOAT_EQ(r.spent, 0.5f * cost);
    EXPECT_FLOAT_EQ(s.pool, 100.0f - 0.5f * cost);
    MagicPlayerState t;
    t.burden = 70.0f;
    EXPECT_EQ(Cast_Attempt(t, big, Mana_Find("fire"), 0.999f).outcome, CastOutcome::Cast) << "a high roll goes off";
}

TEST(SpellCast, BigSpellsStrainAndCanBacklash) {
    LoadShipped();
    const Spell big = Make("projectile", { "burn", "light" }, { "power", "range" });
    MagicPlayerState s;
    const CastResult r = Cast_Attempt(s, big, Mana_Find("fire"), 0.9f);
    EXPECT_EQ(r.outcome, CastOutcome::Cast);
    EXPECT_FLOAT_EQ(s.strain, r.spent * kCastStrainPerUnit);
    s.strain = 99.0f;
    EXPECT_TRUE(Cast_Attempt(s, big, Mana_Find("fire"), 0.9f).backlash);
}

TEST(SpellCast, VoidEffectsLeaveBurdenCastOrFizzled) {
    LoadShipped();
    MagicPlayerState s;
    EXPECT_EQ(Cast_Attempt(s, Make("touch", { "dig" }), Mana_Find("void"), 0.9f).outcome, CastOutcome::Cast);
    EXPECT_FLOAT_EQ(s.burden, kCastDirectBurden);
    MagicPlayerState c;
    EXPECT_EQ(Cast_Attempt(c, Make("touch", { "burn" }), Mana_Find("fire"), 0.9f).outcome, CastOutcome::Cast);
    EXPECT_FLOAT_EQ(c.burden, 0.0f);
    MagicPlayerState w;
    w.wardingCharm = true;
    Cast_Attempt(w, Make("touch", { "dig" }), Mana_Find("void"), 0.9f);
    EXPECT_FLOAT_EQ(w.burden, kCastDirectBurden * 0.75f) << "the charm cuts it by a quarter";
}

TEST(SpellCast, AStepCostsThePriceTimesTheBurdenFactorRoundedOnce) {
    LoadShipped();
    PlanStep step; step.casts = 2;
    MagicPlayerState s;
    CastResult r = Cast_AttemptStep(s, step, 316, 0.9f);
    EXPECT_EQ(r.outcome, CastOutcome::Cast);
    EXPECT_FLOAT_EQ(r.spent, 31.6f);
    EXPECT_FLOAT_EQ(r.costFactor, 1.0f);
    EXPECT_FLOAT_EQ(s.pool, 100.0f - 31.6f);

    MagicPlayerState marked; marked.burden = 45.0f;   // Marked: +10%
    r = Cast_AttemptStep(marked, step, 316, 0.9f);
    EXPECT_FLOAT_EQ(r.spent, 34.8f) << "34.76 rounded to a tenth";
    EXPECT_FLOAT_EQ(r.costFactor, 1.1f);

    MagicPlayerState poor; poor.pool = 30.0f;
    EXPECT_EQ(Cast_AttemptStep(poor, step, 316, 0.9f).outcome, CastOutcome::NoMana);
    EXPECT_FLOAT_EQ(poor.pool, 30.0f) << "nothing changes";
    EXPECT_EQ(Cast_AttemptStep(s, step, 0, 0.9f).outcome, CastOutcome::Refused);
}

TEST(SpellCast, AStepLeavesBurdenAndDissonanceStrain) {
    LoadShipped();
    PlanStep step; step.casts = 2; step.burdenNodes = 2; step.dissonancePairs = 1;
    MagicPlayerState s;
    const CastResult r = Cast_AttemptStep(s, step, 240, 0.9f);
    EXPECT_EQ(r.outcome, CastOutcome::Cast);
    EXPECT_FLOAT_EQ(s.burden, 4.0f) << "2 per Void or Rot node";
    EXPECT_FLOAT_EQ(s.strain, 5.0f) << "5 per dissonant pair at any size";

    PlanStep many = step; many.burdenNodes = 6; many.dissonancePairs = 0;
    MagicPlayerState t;
    Cast_AttemptStep(t, many, 240, 0.9f);
    EXPECT_FLOAT_EQ(t.burden, 5.0f) << "at most 5 a cast";

    PlanStep big; big.casts = 6; big.big = true;
    MagicPlayerState u;
    const CastResult b = Cast_AttemptStep(u, big, 765, 0.9f);
    EXPECT_FLOAT_EQ(u.strain, b.spent * kCastStrainPerUnit) << "big steps strain 0.5 a unit";
}

TEST(SpellCast, ParseReadsShapeEffectsAndModifiers) {
    LoadShipped();
    Spell sp;
    ASSERT_TRUE(Spell_Parse("touch:burn+light:power", sp));
    EXPECT_EQ(Spell_Parts(sp), 4);
    EXPECT_TRUE(Spell_Parse("self:heal", sp));
    EXPECT_TRUE(sp.modifiers.empty());
    const Spell keep = sp;
    EXPECT_FALSE(Spell_Parse("touch:fireball", sp));
    EXPECT_FALSE(Spell_Parse("wand:burn", sp));
    EXPECT_FALSE(Spell_Parse("", sp));
    EXPECT_EQ(sp.effects, keep.effects) << "a failed parse leaves the output alone";
}

TEST(SpellCast, ReachAndPowerFollowTheShapeAndModifiers) {
    LoadShipped();
    Spell sp;
    ASSERT_TRUE(Spell_Parse("touch:burn", sp));
    EXPECT_FLOAT_EQ(Cast_ReachMetres(sp), 3.0f);
    EXPECT_FLOAT_EQ(Cast_PowerFactor(sp), 1.0f);
    ASSERT_TRUE(Spell_Parse("touch:burn:power+range", sp));
    EXPECT_FLOAT_EQ(Cast_ReachMetres(sp), 4.5f);
    EXPECT_FLOAT_EQ(Cast_PowerFactor(sp), kCastPowerFactor);
    ASSERT_TRUE(Spell_Parse("self:heal", sp));
    EXPECT_FLOAT_EQ(Cast_ReachMetres(sp), 0.0f);
}

TEST(SpellCast, WindupGrowsWithPartsAndAStaggerInterruptsIt) {
    LoadShipped();
    const Spell one = Make("touch", {}), four = Make("touch", { "burn" }, { "power", "range" });
    EXPECT_FLOAT_EQ(Cast_WindupSeconds(one), kCastWindupBase);
    EXPECT_FLOAT_EQ(Cast_WindupSeconds(four), kCastWindupBase + 3.0f * kCastWindupPerPart);
    CastWindup w;
    EXPECT_EQ(Windup_Step(w, 0.1f, false), WindupStep::Idle);
    Windup_Start(w, one);
    EXPECT_EQ(Windup_Step(w, 0.2f, false), WindupStep::Pending);
    EXPECT_EQ(Windup_Step(w, 0.2f, false), WindupStep::Ready);
    EXPECT_EQ(Windup_Step(w, 0.2f, false), WindupStep::Idle) << "it fires once";
    Windup_Start(w, one);
    EXPECT_EQ(Windup_Step(w, 0.1f, true), WindupStep::Interrupted);
    EXPECT_FALSE(w.active);
}

TEST(SpellCastRefund, GivesBackPoolAndStrain) {
    LoadShipped();
    MagicPlayerState s;
    s.pool = 50.0f;
    s.poolMax = 100.0f;
    s.strain = 10.0f;
    const float refund = Cast_RefundStep(s, 148, 1.0f, true);
    EXPECT_NEAR(refund, 14.8f, 0.001f);
    EXPECT_NEAR(s.pool, 64.8f, 0.001f);
    EXPECT_NEAR(s.strain, 2.6f, 0.001f);
}

TEST(SpellCastRefund, CostFactorScalesAndRoundsToATenth) {
    LoadShipped();
    MagicPlayerState s;
    s.pool = 0.0f;
    s.poolMax = 100.0f;
    const float refund = Cast_RefundStep(s, 148, 1.1f, false);
    EXPECT_NEAR(refund, 16.3f, 0.001f);
    EXPECT_NEAR(s.pool, 16.3f, 0.001f);
}

TEST(SpellCastRefund, NotBigLeavesStrain) {
    LoadShipped();
    MagicPlayerState s;
    s.pool = 0.0f;
    s.poolMax = 100.0f;
    s.strain = 10.0f;
    Cast_RefundStep(s, 148, 1.0f, false);
    EXPECT_FLOAT_EQ(s.strain, 10.0f);
}

TEST(SpellCastRefund, PoolIsCappedButTheReturnIsNot) {
    LoadShipped();
    MagicPlayerState s;
    s.pool = 95.0f;
    s.poolMax = 100.0f;
    const float refund = Cast_RefundStep(s, 148, 1.0f, false);
    EXPECT_NEAR(refund, 14.8f, 0.001f);
    EXPECT_EQ(s.pool, 100.0f);
}

TEST(SpellCastRefund, StrainNeverBelowZero) {
    LoadShipped();
    MagicPlayerState s;
    s.pool = 0.0f;
    s.poolMax = 100.0f;
    s.strain = 1.0f;
    Cast_RefundStep(s, 148, 1.0f, true);
    EXPECT_FLOAT_EQ(s.strain, 0.0f);
}

TEST(SpellCastRefund, NothingToRefund) {
    LoadShipped();
    MagicPlayerState s;
    s.pool = 0.0f;
    s.poolMax = 100.0f;
    s.strain = 10.0f;
    EXPECT_EQ(Cast_RefundStep(s, 0, 1.0f, false), 0.0f);
    EXPECT_EQ(s.pool, 0.0f);
    EXPECT_EQ(s.strain, 10.0f);
    EXPECT_EQ(Cast_RefundStep(s, -5, 1.0f, false), 0.0f);
    EXPECT_EQ(s.pool, 0.0f);
    EXPECT_EQ(s.strain, 10.0f);
}
#endif

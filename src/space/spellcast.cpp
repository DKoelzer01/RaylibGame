#include "spellcast.h"

#include "burden.h"
#include "mana.h"

#include <algorithm>
#include <cmath>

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

void Windup_Start(CastWindup& w, float seconds) {
    w.active = true;
    w.left = seconds;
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
// ---- Unit tests (#1253 U3a, ported to plan steps with #2596): cost, refusals, misfires, strain, burden, the wind-up ----
#include <gtest/gtest.h>

namespace {
void LoadShipped() { ASSERT_TRUE(Mana_Load()); }
}

// (v1's RefusedAndNoManaSpendNothing and ACastTakesTheCostFromThePool live on in AStepCosts... below.)
TEST(SpellCast, MagicSightHoldsBackPartOfThePool) {
    LoadShipped();
    MagicPlayerState s;
    s.sight = true; s.shown = true;
    s.pool = MagicSight_Reserved(s) + 7.0f;  // 7 free: an 8-unit step can't be paid
    PlanStep step; step.casts = 2;
    EXPECT_EQ(Cast_AttemptStep(s, step, 80, 0.9f).outcome, CastOutcome::NoMana);
    s.pool = MagicSight_Reserved(s) + 8.0f;
    EXPECT_EQ(Cast_AttemptStep(s, step, 80, 0.9f).outcome, CastOutcome::Cast);
}

TEST(SpellCast, SmallStepsStrainNothing) {
    LoadShipped();
    PlanStep step; step.casts = 2;
    MagicPlayerState s;
    const CastResult r = Cast_AttemptStep(s, step, 80, 0.9f);
    EXPECT_EQ(r.outcome, CastOutcome::Cast);
    EXPECT_FLOAT_EQ(r.spent, 8.0f);
    EXPECT_FLOAT_EQ(s.pool, 92.0f);
    EXPECT_FALSE(r.backlash);
    EXPECT_FLOAT_EQ(s.strain, 0.0f);
    EXPECT_FLOAT_EQ(s.burden, 0.0f);
}

TEST(SpellCast, BigStepsMisfireAtFrayedAndFizzleForHalf) {
    LoadShipped();
    PlanStep big; big.casts = 5; big.big = true;
    MagicPlayerState s;
    s.burden = 70.0f;
    ASSERT_GT(Burden_MisfireChance(s.burden, 5), 0.0f);
    const float cost = std::floor(24.0f * Burden_CostFactor(s.burden) * 10.0f + 0.5f) / 10.0f;
    const CastResult r = Cast_AttemptStep(s, big, 240, 0.0f);
    EXPECT_EQ(r.outcome, CastOutcome::Fizzled);
    EXPECT_FLOAT_EQ(r.spent, 0.5f * cost);
    EXPECT_FLOAT_EQ(s.pool, 100.0f - 0.5f * cost);
    MagicPlayerState t;
    t.burden = 70.0f;
    EXPECT_EQ(Cast_AttemptStep(t, big, 240, 0.999f).outcome, CastOutcome::Cast) << "a high roll goes off";
}

TEST(SpellCast, BigStepsCanBacklash) {
    LoadShipped();
    PlanStep big; big.casts = 5; big.big = true;
    MagicPlayerState s;
    EXPECT_FALSE(Cast_AttemptStep(s, big, 240, 0.9f).backlash);
    s.strain = 99.0f;
    EXPECT_TRUE(Cast_AttemptStep(s, big, 240, 0.9f).backlash);
}

TEST(SpellCast, TheWardingCharmCutsACastsBurden) {
    LoadShipped();
    PlanStep step; step.casts = 2; step.burdenNodes = 1;
    MagicPlayerState w;
    w.wardingCharm = true;
    Cast_AttemptStep(w, step, 80, 0.9f);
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

TEST(SpellCast, AWindupFiresOnceAndAStaggerInterruptsIt) {
    CastWindup w;
    EXPECT_EQ(Windup_Step(w, 0.1f, false), WindupStep::Idle);
    Windup_Start(w, kCastWindupBase);
    EXPECT_EQ(Windup_Step(w, 0.2f, false), WindupStep::Pending);
    EXPECT_EQ(Windup_Step(w, 0.2f, false), WindupStep::Ready);
    EXPECT_EQ(Windup_Step(w, 0.2f, false), WindupStep::Idle) << "it fires once";
    Windup_Start(w, kCastWindupBase);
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

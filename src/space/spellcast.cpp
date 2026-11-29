#include "spellcast.h"

#include "burden.h"
#include "mana.h"

#include <algorithm>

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
#endif

#include "forbiddenmagic.h"

#include <algorithm>

namespace {
constexpr float kTaintMax = 100.0f;
constexpr float kTaintDecayPerSec = 100.0f / 1800.0f; // a full bar fades in 30 sim minutes
constexpr float kMarkedAt = 1.0f, kTaintedAt = 30.0f, kCondemnedAt = 70.0f;
constexpr float kBurdenMulMax = 0.5f; // +50% mana strain at full taint
}

void Forbidden_Record(ForbiddenState& s, float severity) {
    if (severity <= 0.0f) return;
    s.taint = std::min(kTaintMax, s.taint + severity);
}

void Forbidden_Tick(ForbiddenState& s, float dt) {
    if (dt <= 0.0f) return;
    s.taint = std::max(0.0f, s.taint - kTaintDecayPerSec * dt);
}

float Forbidden_BurdenMul(const ForbiddenState& s) {
    return 1.0f + kBurdenMulMax * (s.taint / kTaintMax);
}

ForbiddenCosts Forbidden_Costs(int rings) {
    ForbiddenCosts c;
    if (rings <= 0) return c;
    c.strain = 10.0f * (float)rings; // GUESS (#3799): strain per forbidden ring
    c.burden = 4.0f * (float)rings;  // GUESS (#3799): burden per forbidden ring
    return c;
}

ForbiddenLevel Forbidden_Level(const ForbiddenState& s) {
    if (s.taint >= kCondemnedAt) return ForbiddenLevel::Condemned;
    if (s.taint >= kTaintedAt) return ForbiddenLevel::Tainted;
    if (s.taint >= kMarkedAt) return ForbiddenLevel::Marked;
    return ForbiddenLevel::None;
}

const char* Forbidden_LevelName(ForbiddenLevel l) {
    switch (l) {
        case ForbiddenLevel::None: return "None";
        case ForbiddenLevel::Marked: return "Marked";
        case ForbiddenLevel::Tainted: return "Tainted";
        case ForbiddenLevel::Condemned: return "Condemned";
    }
    return "";
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(ForbiddenMagic, RecordRaisesAndClamps) {
    ForbiddenState s;
    Forbidden_Record(s, 5.0f);
    EXPECT_FLOAT_EQ(s.taint, 5.0f);
    Forbidden_Record(s, 200.0f);
    EXPECT_FLOAT_EQ(s.taint, 100.0f);
    Forbidden_Record(s, -1.0f);
    EXPECT_FLOAT_EQ(s.taint, 100.0f);
}

TEST(ForbiddenMagic, TickDecaysSlowly) {
    ForbiddenState s;
    s.taint = 100.0f;
    Forbidden_Tick(s, 1800.0f);
    EXPECT_NEAR(s.taint, 0.0f, 0.001f);
    s.taint = 100.0f;
    Forbidden_Tick(s, -5.0f);
    EXPECT_FLOAT_EQ(s.taint, 100.0f);
    s.taint = 60.0f;
    const float before = s.taint;
    Forbidden_Tick(s, 60.0f);
    EXPECT_NEAR(s.taint, before - 60.0f * kTaintDecayPerSec, 0.001f);
    EXPECT_GT(s.taint, 0.0f);
}

TEST(ForbiddenMagic, LevelsAtThresholds) {
    ForbiddenState s;
    s.taint = 0.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::None);
    s.taint = 0.9f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::None);
    s.taint = 1.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Marked);
    s.taint = 29.9f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Marked);
    s.taint = 30.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Tainted);
    s.taint = 69.9f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Tainted);
    s.taint = 70.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Condemned);
    s.taint = 100.0f;
    EXPECT_EQ(Forbidden_Level(s), ForbiddenLevel::Condemned);
    EXPECT_STREQ(Forbidden_LevelName(ForbiddenLevel::None), "None");
    EXPECT_STREQ(Forbidden_LevelName(ForbiddenLevel::Marked), "Marked");
    EXPECT_STREQ(Forbidden_LevelName(ForbiddenLevel::Tainted), "Tainted");
    EXPECT_STREQ(Forbidden_LevelName(ForbiddenLevel::Condemned), "Condemned");
}

TEST(ForbiddenMagic, BurdenMultiplierIsMonotonic) {
    ForbiddenState s;
    s.taint = 0.0f;
    EXPECT_FLOAT_EQ(Forbidden_BurdenMul(s), 1.0f);
    s.taint = 100.0f;
    EXPECT_FLOAT_EQ(Forbidden_BurdenMul(s), 1.5f);
    s.taint = 30.0f;
    const float mul30 = Forbidden_BurdenMul(s);
    s.taint = 10.0f;
    const float mul10 = Forbidden_BurdenMul(s);
    s.taint = 0.0f;
    const float mul0 = Forbidden_BurdenMul(s);
    EXPECT_GT(mul30, mul10);
    EXPECT_GT(mul10, mul0);
}

TEST(ForbiddenMagic, EventDefaultsAndCostsScaleWithRings) {
    ForbiddenCastEvent ev;
    EXPECT_EQ(ev.casterId, 0u);
    EXPECT_EQ(ev.day, 0);
    EXPECT_EQ(ev.rings, 1);
    EXPECT_TRUE(ev.witnessCreatures.empty());
    const ForbiddenCosts c1 = Forbidden_Costs(1);
    EXPECT_FLOAT_EQ(c1.strain, 10.0f);
    EXPECT_FLOAT_EQ(c1.burden, 4.0f);
    const ForbiddenCosts c3 = Forbidden_Costs(3);
    EXPECT_FLOAT_EQ(c3.strain, 30.0f);
    EXPECT_FLOAT_EQ(c3.burden, 12.0f);
    const ForbiddenCosts c0 = Forbidden_Costs(0);
    EXPECT_FLOAT_EQ(c0.strain, 0.0f);
    EXPECT_FLOAT_EQ(c0.burden, 0.0f);
    const ForbiddenCosts cneg = Forbidden_Costs(-2);
    EXPECT_FLOAT_EQ(cneg.strain, 0.0f);
    EXPECT_FLOAT_EQ(cneg.burden, 0.0f);
}
#endif

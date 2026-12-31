#include "mastery.h"

#include <algorithm>
#include <cmath>

int Mastery_Rank(const MasteryState& s, const std::string& key) {
    auto it = s.rank.find(key);
    return it == s.rank.end() ? 0 : std::clamp(it->second, 0, kMasteryMaxRank);
}

double Mastery_Progress(const MasteryState& s, const std::string& key) {
    const int r = Mastery_Rank(s, key);
    if (r >= kMasteryMaxRank) return 1.0;
    auto it = s.xp.find(key);
    return it == s.xp.end() ? 0.0 : std::clamp(it->second / kMasteryBar[r], 0.0, 1.0);
}

void Mastery_AddUse(MasteryState& s, const std::string& key, double amount) {
    const int r = Mastery_Rank(s, key);
    if (!std::isfinite(amount) || amount <= 0.0 || r >= kMasteryMaxRank) return; // an infinite amount must not fill the bar
    double& have = s.xp[key];
    have = std::min(have + amount, kMasteryBar[r]);
}

bool Mastery_CanConfirm(const MasteryState& s, const std::string& key) {
    return Mastery_Rank(s, key) < kMasteryMaxRank && Mastery_Progress(s, key) >= 1.0;
}

bool Mastery_Confirm(MasteryState& s, const std::string& key) {
    if (!Mastery_CanConfirm(s, key)) return false;
    s.rank[key] = Mastery_Rank(s, key) + 1;
    s.xp.erase(key);
    return true;
}

float Mastery_StrainScale(const MasteryState& s, const std::string& key) {
    return 1.0f - kMasteryStrainCutPerRank * (float)Mastery_Rank(s, key);
}

int Mastery_RingLimit(const MasteryState& s, const std::string& key, int tierCap) {
    const int r = Mastery_Rank(s, key);
    return tierCap + (r >= kMasteryRingRankA ? 1 : 0) + (r >= kMasteryRingRankB ? 1 : 0);
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3808 step 3): the bar, the trial gate, the top rank, strain and rings ----
#include <cmath>
#include <gtest/gtest.h>
#include <limits>

TEST(Mastery, UseFillsTheBarAndStops) {
    MasteryState s;
    EXPECT_EQ(Mastery_Rank(s, "verb:shape"), 0);
    Mastery_AddUse(s, "verb:shape", kMasteryBar[0] / 2);
    EXPECT_DOUBLE_EQ(Mastery_Progress(s, "verb:shape"), 0.5);
    EXPECT_FALSE(Mastery_CanConfirm(s, "verb:shape"));
    EXPECT_FALSE(Mastery_Confirm(s, "verb:shape"));
    Mastery_AddUse(s, "verb:shape", kMasteryBar[0] * 3);
    EXPECT_DOUBLE_EQ(s.xp["verb:shape"], kMasteryBar[0]);
    EXPECT_TRUE(Mastery_CanConfirm(s, "verb:shape"));
    EXPECT_EQ(Mastery_Rank(s, "verb:shape"), 0) << "no rank without the trial";
    EXPECT_DOUBLE_EQ(Mastery_Progress(s, "aspect:fire"), 0.0) << "keys are independent";
}

TEST(Mastery, ConfirmsOneRankAtATimeUpToTheTop) {
    MasteryState s;
    for (int r = 0; r < kMasteryMaxRank; ++r) {
        Mastery_AddUse(s, "aspect:fire", 1e9);
        ASSERT_TRUE(Mastery_Confirm(s, "aspect:fire"));
        EXPECT_EQ(Mastery_Rank(s, "aspect:fire"), r + 1);
        EXPECT_FALSE(Mastery_Confirm(s, "aspect:fire")) << "the new bar starts empty";
    }
    Mastery_AddUse(s, "aspect:fire", 1e9);
    EXPECT_FALSE(Mastery_CanConfirm(s, "aspect:fire"));
    EXPECT_DOUBLE_EQ(Mastery_Progress(s, "aspect:fire"), 1.0);
    EXPECT_EQ(s.xp.count("aspect:fire"), 0u) << "no bar past the top rank";
    EXPECT_EQ(Mastery_Rank(s, "aspect:fire"), kMasteryMaxRank);
}

TEST(Mastery, IgnoresZeroNegativeAndNonFiniteUse) {
    MasteryState s;
    Mastery_AddUse(s, "verb:push", 0.0);
    Mastery_AddUse(s, "verb:push", -5.0);
    Mastery_AddUse(s, "verb:push", std::nan(""));
    Mastery_AddUse(s, "verb:push", std::numeric_limits<double>::infinity());
    EXPECT_TRUE(s.xp.empty());
}

TEST(Mastery, StoredRankOutOfBoundsIsClamped) {
    MasteryState s;
    s.rank["verb:bind"] = -3;
    EXPECT_EQ(Mastery_Rank(s, "verb:bind"), 0);
    s.rank["verb:bind"] = 99;
    EXPECT_EQ(Mastery_Rank(s, "verb:bind"), kMasteryMaxRank);
    EXPECT_FALSE(Mastery_CanConfirm(s, "verb:bind"));
}

TEST(Mastery, RanksCutStrainAndAddRings) {
    MasteryState s;
    const float scale[] = { 1.0f, 0.92f, 0.84f, 0.76f, 0.68f, 0.6f };
    const int rings[] = { 1, 1, 1, 2, 2, 3 };
    for (int r = 0; r <= kMasteryMaxRank; ++r) {
        s.rank["verb:ward"] = r;
        EXPECT_NEAR(Mastery_StrainScale(s, "verb:ward"), scale[r], 1e-6f) << r;
        EXPECT_EQ(Mastery_RingLimit(s, "verb:ward", 1), rings[r]) << r;
        EXPECT_EQ(Mastery_RingLimit(s, "verb:ward", 3), rings[r] + 2) << r;
    }
}
#endif

#include "llm/llm_replystats.h"

#include <algorithm>
#include <vector>

LlmReplyStats LlmReplyStatsCompute(const std::vector<size_t>& lengths, size_t cap) {
    LlmReplyStats rs;
    rs.n = lengths.size();
    if (lengths.empty()) return rs;

    std::vector<size_t> sorted = lengths;
    std::sort(sorted.begin(), sorted.end());

    // Nearest rank: index ceil(pct/100*n)-1, integer arithmetic (no float rounding), clamped to [0, n-1].
    auto nearestRank = [&sorted](size_t pct) -> double {
        size_t rank = (pct * sorted.size() + 99) / 100;
        if (rank < 1) rank = 1;
        if (rank > sorted.size()) rank = sorted.size();
        return static_cast<double>(sorted[rank - 1]);
    };

    rs.p50 = nearestRank(50);
    rs.p95 = nearestRank(95);
    rs.maxTokens = sorted.back();

    size_t over = 0;
    for (size_t v : sorted) {
        if (v > cap) ++over;
    }
    rs.overPct = 100.0 * static_cast<double>(over) / static_cast<double>(rs.n);

    return rs;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(LlmReplyStats, EmptyIsZero) {
    LlmReplyStats rs = LlmReplyStatsCompute({}, 44);
    EXPECT_EQ(rs.n, 0u);
    EXPECT_EQ(rs.p50, 0.0);
    EXPECT_EQ(rs.p95, 0.0);
    EXPECT_EQ(rs.maxTokens, 0u);
    EXPECT_EQ(rs.overPct, 0.0);
}

TEST(LlmReplyStats, PercentilesNearestRank) {
    std::vector<size_t> lengths;
    for (size_t i = 1; i <= 100; ++i) lengths.push_back(i);
    LlmReplyStats rs = LlmReplyStatsCompute(lengths, 44);
    EXPECT_EQ(rs.n, 100u);
    EXPECT_EQ(rs.p50, 50.0);
    EXPECT_EQ(rs.p95, 95.0);
    EXPECT_EQ(rs.maxTokens, 100u);

    std::vector<size_t> rev(lengths.rbegin(), lengths.rend());
    LlmReplyStats rsRev = LlmReplyStatsCompute(rev, 44);
    EXPECT_EQ(rsRev.n, 100u);
    EXPECT_EQ(rsRev.p50, 50.0);
    EXPECT_EQ(rsRev.p95, 95.0);
    EXPECT_EQ(rsRev.maxTokens, 100u);
}

TEST(LlmReplyStats, OverCapShare) {
    LlmReplyStats rs = LlmReplyStatsCompute({1, 2, 3, 4, 5, 6, 7, 45, 46, 47}, 44);
    EXPECT_EQ(rs.n, 10u);
    EXPECT_EQ(rs.overPct, 30.0);
}
#endif  // RAYLIBGAME_UNIT_TESTS

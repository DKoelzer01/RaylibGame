#include "trader_lines.h"

#include <fstream>
#include <sstream>

namespace {

// Sentence rule mirrors ClauseOk in src/engine/llm/aivalidate_trade.cpp:46:
// 2..70 bytes, first byte a letter or '\'', later bytes letters, space, ,. ;!?'-.
bool SentenceOk(const std::string& s) {
    if (s.size() < 2 || s.size() > 70) return false;
    if (!((s[0] >= 'A' && s[0] <= 'Z') || (s[0] >= 'a' && s[0] <= 'z') || s[0] == '\'')) return false;
    for (size_t i = 1; i < s.size(); ++i) {
        char c = s[i];
        if (!((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == ' ' || c == ',' || c == '.' ||
              c == ';' || c == '!' || c == '?' || c == '\'' || c == '-')) return false;
    }
    return true;
}

bool IsKnownCase(const std::string& name) {
    static const char* kCases[] = {"offer_sell", "offer_buy",   "counter_sell", "counter_buy",
                                   "accept_sell", "accept_buy", "no_sell",      "no_buy",
                                   "sold_out",    "insult",     "junk",         "offworld"};
    for (const char* c : kCases) {
        if (name == c) return true;
    }
    return false;
}

} // namespace

void TraderLines_LoadText(const std::string& text, TraderLineSet* out) {
    // Reset first: a reload replaces any previous contents, never appends.
    *out = TraderLineSet{};
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back(); // tolerate CRLF files
        if (line.empty() || line[0] == '#') continue;               // blank and comment lines are not skipped counts
        const size_t bar = line.find('|');
        if (bar == std::string::npos) {
            ++out->skipped;
            continue;
        }
        const std::string name = line.substr(0, bar);
        const std::string sentence = line.substr(bar + 1);
        if (!IsKnownCase(name) || !SentenceOk(sentence)) {
            ++out->skipped;
            continue;
        }
        out->byCase[name].push_back(sentence);
    }
}

void TraderLines_LoadFile(const std::string& path, TraderLineSet* out) {
    std::ifstream in(path);
    if (!in) {
        // A missing sentence file is not an error: the caller just has no lines.
        *out = TraderLineSet{};
        return;
    }
    std::ostringstream buffer;
    buffer << in.rdbuf();
    TraderLines_LoadText(buffer.str(), out);
}

int TraderLines_Pick(const TraderLineSet& set, const std::string& caseName, uint32_t random, int last) {
    const auto it = set.byCase.find(caseName);
    if (it == set.byCase.end() || it->second.empty()) return -1;
    const int n = static_cast<int>(it->second.size());
    if (n == 1) return 0;
    if (last < 0 || last >= n) return static_cast<int>(random % static_cast<uint32_t>(n));
    // Draw from the n-1 other indices, then shift past last so last is never returned.
    const int r = static_cast<int>(random % static_cast<uint32_t>(n - 1));
    return r >= last ? r + 1 : r;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <set>

#include "textsafe.h"
#include "unit_helpers.h"

TEST(TraderLines, ParsesGoodCommentAndUnknown) {
    TraderLineSet set;
    TraderLines_LoadText("# a comment\n"
                         "\n"
                         "offer_sell|Zorblat seeks plinx\n"
                         "offer_sell|Frobniq offers wizzle\n"
                         "junk|Gloop gloop gloop\n"
                         "bogus_case|Zorblat seeks plinx\n"
                         "no pipe here\n",
                          &set);
    ASSERT_EQ(set.byCase.size(), 2u);
    ASSERT_EQ(set.byCase.at("offer_sell").size(), 2u);
    EXPECT_EQ(set.byCase.at("offer_sell")[0], "Zorblat seeks plinx");
    EXPECT_EQ(set.byCase.at("offer_sell")[1], "Frobniq offers wizzle");
    ASSERT_EQ(set.byCase.at("junk").size(), 1u);
    EXPECT_EQ(set.byCase.at("junk")[0], "Gloop gloop gloop");
    EXPECT_EQ(set.skipped, 2);
}

TEST(TraderLines, RejectsBadSentences) {
    TraderLineSet set;
    TraderLines_LoadText("offer_sell|X\n"
                         "offer_sell|" + std::string(71, 'A') + "\n"
                         "offer_sell|Zorblat 9 plinx\n"
                         "offer_sell|9zorblat plinx\n",
                          &set);
    EXPECT_TRUE(set.byCase.empty());
    EXPECT_EQ(set.skipped, 4);
}

TEST(TraderLines, MissingFileIsEmpty) {
    TraderLineSet set;
    set.skipped = 7;
    TraderLines_LoadFile("no_such_trader_lines_file_6882.txt", &set);
    EXPECT_TRUE(set.byCase.empty());
    EXPECT_EQ(set.skipped, 0);
}

TEST(TraderLines, PickReachesEveryIndexNoLast) {
    TraderLineSet set;
    TraderLines_LoadText("offer_sell|Zorblat seeks plinx\n"
                         "offer_sell|Frobniq offers wizzle\n"
                         "offer_buy|Snazzle takes quorx\n"
                         "offer_buy|Wibbly wants zanzu\n"
                         "offer_buy|Gloop gloop gloop\n",
                          &set);
    for (int last : {-1, 99}) {
        for (const char* name : {"offer_sell", "offer_buy"}) {
            const int n = static_cast<int>(set.byCase.at(name).size());
            std::vector<bool> seen(static_cast<size_t>(n), false);
            for (uint32_t r = 0; r < 1000; ++r) {
                const int pick = TraderLines_Pick(set, name, r, last);
                ASSERT_GE(pick, 0);
                ASSERT_LT(pick, n);
                seen[static_cast<size_t>(pick)] = true;
            }
            for (int i = 0; i < n; ++i) EXPECT_TRUE(seen[static_cast<size_t>(i)]);
        }
    }
}

TEST(TraderLines, PickValidLastNeverRepeats) {
    TraderLineSet set;
    TraderLines_LoadText("offer_sell|Zorblat seeks plinx\n"
                         "offer_sell|Frobniq offers wizzle\n"
                         "offer_sell|Snazzle takes quorx\n",
                          &set);
    for (int last = 0; last < 3; ++last) {
        std::vector<bool> seen(3, false);
        for (uint32_t r = 0; r < 1000; ++r) {
            const int pick = TraderLines_Pick(set, "offer_sell", r, last);
            ASSERT_GE(pick, 0);
            ASSERT_LT(pick, 3);
            EXPECT_NE(pick, last);
            seen[static_cast<size_t>(pick)] = true;
        }
        for (int i = 0; i < 3; ++i) {
            if (i != last) EXPECT_TRUE(seen[static_cast<size_t>(i)]);
        }
    }
}

TEST(TraderLines, PickSingleAndNone) {
    TraderLineSet set;
    TraderLines_LoadText("offer_sell|Zorblat seeks plinx\n", &set);
    for (uint32_t r : {0u, 1u, 999u}) {
        for (int last : {-1, 0, 99}) EXPECT_EQ(TraderLines_Pick(set, "offer_sell", r, last), 0);
    }
    TraderLineSet empty;
    EXPECT_EQ(TraderLines_Pick(empty, "offer_sell", 0, -1), -1);
    EXPECT_EQ(TraderLines_Pick(set, "unknown_case", 0, -1), -1);
}

TEST(TraderLines, ShippedFileLoadsEveryLine) {
    TraderLineSet set;
    TraderLines_LoadFile("resources/data/trader_lines.txt", &set);
    EXPECT_EQ(set.skipped, 0);
    EXPECT_EQ(set.byCase.size(), 12u);
    for (const char* name : {"offer_sell", "offer_buy", "counter_sell", "counter_buy",
                             "accept_sell", "accept_buy", "insult"}) {
        ASSERT_TRUE(set.byCase.count(name));
        EXPECT_EQ(set.byCase.at(name).size(), 6u);
    }
    for (const char* name : {"no_sell", "no_buy", "sold_out", "junk"}) {
        ASSERT_TRUE(set.byCase.count(name));
        EXPECT_EQ(set.byCase.at(name).size(), 4u);
    }
    ASSERT_TRUE(set.byCase.count("offworld"));
    EXPECT_EQ(set.byCase.at("offworld").size(), 8u);
    EXPECT_GT(TextSafe_LoadWordsFile("resources/data/profanity.txt"), 0);
    std::set<std::string> all;
    for (const auto& [name, sentences] : set.byCase) {
        for (const std::string& sentence : sentences) {
            EXPECT_TRUE(all.insert(sentence).second);
            EXPECT_FALSE(TextSafe_HasProfanity(sentence)) << sentence;
        }
    }
}

#endif // RAYLIBGAME_UNIT_TESTS

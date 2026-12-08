#include "structplan.h"

#include <cstdio>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace {

// Facts indexed by (kind, slot) in file order.
using FactKey = std::pair<std::string, std::string>; // (kind, slot)

const std::map<FactKey, std::vector<std::string>>& BuildFactTable() {
    static const std::map<FactKey, std::vector<std::string>> table = []() {
        std::map<FactKey, std::vector<std::string>> t;
        FILE* f = fopen("resources/data/structure_facts.txt", "r");
        if (!f) return t;
        char line[1024];
        while (fgets(line, sizeof line, f)) {
            // Strip trailing newline/carriage-return.
            line[strcspn(line, "\r\n")] = 0;
            // Skip blank lines and comments.
            if (line[0] == '#') continue;
            bool blank = true;
            for (const char* c = line; *c; ++c) { if (*c != ' ') { blank = false; break; } }
            if (blank) continue;
            // Parse: token1 = kind, token2 = slot, rest = text.
            const char* p = line;
            while (*p == ' ') ++p;
            const char* kindStart = p;
            while (*p && *p != ' ') ++p;
            std::string kind(kindStart, p);
            while (*p == ' ') ++p;
            const char* slotStart = p;
            while (*p && *p != ' ') ++p;
            std::string slot(slotStart, p);
            while (*p == ' ') ++p;
            std::string text(p);
            if (!kind.empty() && !slot.empty() && !text.empty()) {
                t[{kind, slot}].push_back(std::move(text));
            }
        }
        fclose(f);
        return t;
    }();
    return table;
}

} // namespace

SiteBrief StructPlan_PlaceholderBrief(const std::string& kind, const std::string& biome, unsigned seed) {
    SiteBrief brief;
    brief.kind = kind;
    brief.biome = biome;
    brief.partBudget = (kind == "ruin") ? 360 : 160;

    const auto& table = BuildFactTable();
    const char* slots[] = { "@builder", "@event", "@owner" };
    for (const char* slot : slots) {
        auto it = table.find({ kind, slot });
        if (it != table.end() && !it->second.empty()) {
            unsigned idx = seed % static_cast<unsigned>(it->second.size());
            brief.facts.emplace_back(slot, it->second[idx]);
        }
    }
    return brief;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(StructPlanRules, PlaceholderBriefFacts) {
    // ruin seed 0
    {
        SiteBrief brief = StructPlan_PlaceholderBrief("ruin", "forest", 0);
        EXPECT_EQ(brief.kind, "ruin");
        EXPECT_EQ(brief.biome, "forest");
        EXPECT_EQ(brief.partBudget, 360);
        ASSERT_EQ(brief.facts.size(), 3u);
        EXPECT_EQ(brief.facts[0].first, "@builder");
        EXPECT_EQ(brief.facts[0].second, "a mason");
        EXPECT_EQ(brief.facts[1].first, "@event");
        EXPECT_EQ(brief.facts[1].second, "a storm");
        EXPECT_EQ(brief.facts[2].first, "@owner");
        EXPECT_EQ(brief.facts[2].second, "a grain guild");
    }
    // ruin seed 3 -> 3 % 3 == 0, so facts[0] second == "a mason"
    {
        SiteBrief brief = StructPlan_PlaceholderBrief("ruin", "forest", 3);
        ASSERT_EQ(brief.facts.size(), 3u);
        EXPECT_EQ(brief.facts[0].second, "a mason");
    }
    // camp seed 1
    {
        SiteBrief brief = StructPlan_PlaceholderBrief("camp", "meadow", 1);
        EXPECT_EQ(brief.partBudget, 160);
        ASSERT_EQ(brief.facts.size(), 3u);
        EXPECT_EQ(brief.facts[0].second, "a scout");
        EXPECT_EQ(brief.facts[2].second, "a survey party");
    }
}

#endif // RAYLIBGAME_UNIT_TESTS

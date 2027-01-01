#include "structplan.h"

#include <algorithm>
#include <cstdio>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace {

// Same pair as the other structplan files: a hash to seed the stream and one uniform draw from it.
uint32_t Hash(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return (uint32_t)x;
}
float Unit(uint32_t& s) { s = Hash(s + 0x9e3779b97f4a7c15ull); return (s >> 8) * (1.0f / 16777216.0f); }

// Weighted pick over a style's name/weight list; weights are relative, only their sum matters.
std::string SpPick(const std::vector<std::pair<std::string, float>>& list, uint32_t& rng) {
    float total = 0.f;
    for (const auto& e : list) total += e.second;
    float r = Unit(rng) * total;
    for (const auto& e : list) {
        r -= e.second;
        if (r < 0.f) return e.first;
    }
    return list.back().first;
}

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

std::string StructPlan_RuleWrite(const SiteBrief& brief, unsigned seed) {
    // Room count: 2..5 for a ruin, 2..3 otherwise.
    const int n = 2 + (brief.kind == "ruin" ? (int)(seed % 4) : (int)(seed % 2));
    // The non-entry rooms cycle the kind's tags from (seed / 4) % 4.
    static const char* kRuinTags[] = { "hall", "storage", "sleeping", "shrine" };
    static const char* kCampTags[] = { "hearth", "sleeping", "storage", "hearth" };
    const char* const* tags = (brief.kind == "ruin") ? kRuinTags : kCampTags;
    const unsigned start = (seed / 4) % 4;

    std::string out;
    out += "plan 1\n";
    out += "name Rule write " + brief.kind + "\n";
    out += "kind " + brief.kind + "\n";
    out += "biomes " + brief.biome + "\n";
    out += "style stone_brick oak_planks\n";
    // Footprint in cells: n rooms of 8 cells in a row, with one room of slack each way (the layout slides rooms).
    out += "footprint " + std::to_string(n * 8 + 8) + " 16\n";
    out += "floors 1\n";
    out += "roof none\n";
    out += "story entry \"Built by @builder for the valley folk.\"\n"; // the builder resolves @builder from the brief
    for (int i = 0; i < n; ++i) {
        // Room ids are letters from 'a' on; the first room is the entry.
        const std::string id(1, (char)('a' + i));
        const std::string tag = (i == 0) ? "entry" : tags[(start + (unsigned)(i - 1)) % 4u];
        out += "room " + id + " 0 8 8 " + tag + "\n";
    }
    out += "link outside a door\n";
    for (int i = 1; i < n; ++i) {
        const std::string a(1, (char)('a' + i - 1)), b(1, (char)('a' + i));
        out += "link " + a + " " + b + " door\n";
    }
    if (brief.kind == "ruin") out += "loot a ruin_common\n";
    if (brief.kind == "camp") out += "loot a camp_supplies\n";
    return out;
}

std::string StructPlan_RuleWriteV2(const SiteBrief& brief, unsigned seed) {
    uint32_t rng = Hash(seed);
    const StructKind* k = StructKind_Get(brief.building);
    const BuildingStyle* st = StructStyle_Get(brief.culture);
    // Storeys from the brief, kept inside the kind's range so the checks accept the plan.
    int storeys = 1;
    if (k) storeys = std::min(std::max(brief.storeys, k->storeysMin), k->storeysMax);

    // Rooms as (tag, size class); the first room is the entry for its kind.
    std::vector<std::pair<std::string, char>> rooms;
    if (brief.building == "cottage") {
        rooms.push_back({ "entry", 'S' });
        rooms.push_back({ "hearth", 'S' });
        rooms.push_back({ "sleeping", 'M' });
    } else if (brief.building == "hall") {
        rooms.push_back({ "hall", 'L' });
        const int extra = 1 + (int)(seed % 3); // 1..3 filler rooms, alternating storage and sleeping
        for (int i = 0; i < extra; ++i) rooms.push_back({ (i % 2 == 0) ? "storage" : "sleeping", 'M' });
    } else if (brief.building == "temple") {
        rooms.push_back({ "hall", 'L' });
        rooms.push_back({ "shrine", 'M' });
    } else if (brief.building == "hab") {
        rooms.push_back({ "entry", 'M' });
        const int extra = 2 + (int)(seed % 3); // 2..4 filler rooms, cycling sleeping, storage, hearth
        static const char* kHabTags[] = { "sleeping", "storage", "hearth" };
        for (int i = 0; i < extra; ++i) rooms.push_back({ kHabTags[i % 3], (i % 3 == 1) ? 'S' : 'M' });
    } else if (brief.building == "depot") {
        rooms.push_back({ "hall", 'L' });
        rooms.push_back({ "storage", 'M' });
    } else if (brief.building == "workshop") {
        rooms.push_back({ "hall", 'L' });
        rooms.push_back({ "workshop", 'M' });
        rooms.push_back({ "storage", 'M' });
    } else {
        rooms.push_back({ "entry", 'M' });
        rooms.push_back({ "sleeping", 'M' });
    }

    // (#3563) Bigger size classes carry a longer program: medium +2 rooms, large +4, alternating storage and sleeping.
    const int moreRooms = brief.size == "medium" ? 2 : brief.size == "large" ? 4 : 0;
    for (int i = 0; i < moreRooms; ++i) rooms.push_back({ (i % 2 == 0) ? "storage" : "sleeping", 'M' });

    // Two storeys with at least two rooms split the rooms in half: from index N/2 up goes to floor 1.
    const int n = (int)rooms.size();
    const int split = (storeys >= 2 && n >= 2) ? n / 2 : n;
    std::vector<int> floors(n, 0);
    for (int i = split; i < n; ++i) floors[i] = 1;

    std::string out;
    out += "plan 2\n";
    out += "name Rule write v2 " + brief.building + "\n";
    out += "building " + brief.building + "\n";
    out += "culture " + brief.culture + "\n";
    out += "size " + brief.size + "\n";
    out += "storeys " + std::to_string(storeys) + "\n";
    if (st) {
        // The style's own form and roof; a line is left out when the style has no such list.
        if (!st->forms.empty()) out += "form " + SpPick(st->forms, rng) + "\n";
        // A brief roof is honoured only when it names one of the style's roofs; otherwise fall back to a pick.
        bool briefRoof = false;
        if (!brief.roof.empty()) {
            for (const auto& r : st->roofs) if (r.first == brief.roof) { briefRoof = true; break; }
        }
        if (briefRoof) out += "roof " + brief.roof + "\n";
        else if (!st->roofs.empty()) out += "roof " + SpPick(st->roofs, rng) + "\n";
        // Up to 5 features, each kept with a half chance.
        int want = (int)(Unit(rng) * 5.f);
        if (want > (int)st->features.size()) want = (int)st->features.size();
        int written = 0;
        for (const auto& f : st->features) {
            if (written >= want) break;
            if (Unit(rng) < 0.5f) { out += "feature " + f.first + "\n"; ++written; }
        }
    }
    for (int i = 0; i < n; ++i) {
        out += "room r" + std::to_string(i + 1) + " " + rooms[i].first + " "
             + std::string(1, rooms[i].second) + " " + std::to_string(floors[i]) + "\n";
    }
    out += "link outside r1 door\n";
    for (int i = 1; i < n; ++i) {
        const bool sameFloor = floors[i] == floors[i - 1];
        out += "link r" + std::to_string(i) + " r" + std::to_string(i + 1) + " "
             + (sameFloor ? "open" : "stair") + "\n";
    }
    return out;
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

TEST(StructPlanRules, RuleWriteValid) {
  for (const char* kind : { "ruin", "camp" })
    for (unsigned s = 0; s < 200; ++s) {
      std::vector<SpIssue> iss;
      EXPECT_TRUE(StructPlan_ValidateSeeds(StructPlan_RuleWrite(StructPlan_PlaceholderBrief(kind, "Meadow", s), s), iss)) << kind << " " << s << ": " << (iss.empty() ? "" : iss[0].message);
    }
}

TEST(StructPlanRules, RuleWriteV2PassesCheck200Seeds) {
  for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
    const StructKind* k = StructKind_Get(kindName);
    ASSERT_TRUE(k != nullptr) << kindName;
    for (const std::string& culture : k->cultures) {
      const BuildingStyle* st = StructStyle_Get(culture);
      if (st == nullptr) continue;
      for (const char* size : { "tiny", "small" }) {
        for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys) {
          for (unsigned seed = 0; seed < 200; ++seed) {
          SiteBrief brief;
            brief.building = kindName;
            brief.culture = culture;
            brief.size = size;
            brief.storeys = storeys;
            const std::string text = StructPlan_RuleWriteV2(brief, seed);
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(text, p, err)) << err;
            std::vector<SpIssue> issues;
            StructPlan_CheckPlan(p, issues);
            EXPECT_TRUE(issues.empty()) << kindName << " " << culture << " " << size << " "
              << storeys << " " << seed << ": " << (issues.empty() ? "" : issues[0].message);
            EXPECT_EQ(StructPlan_RuleWriteV2(brief, seed), text); // same brief and seed, same text
          }
        }
      }
    }
  }
}

TEST(StructPlanRules, MoreRoomsInBiggerClasses) {
  // The plan text begins "plan 2", so scanning for "\nroom " needs no check of the start.
  const auto countRooms = [](const std::string& text) {
    int n = 0;
    size_t pos = 0;
    while ((pos = text.find("\nroom ", pos)) != std::string::npos) { ++n; pos += 6; }
    return n;
  };
  for (const char* building : { "cottage", "hall", "hab" }) {
    const std::string culture = std::string(building) == "hab" ? "colony" : "medieval";
    for (int storeys = 1; storeys <= 1; ++storeys) {
      for (unsigned seed = 0; seed <= 9; ++seed) {
        SiteBrief brief;
        brief.building = building;
        brief.culture = culture;
        brief.storeys = storeys;
        brief.size = "tiny";
        const int tiny = countRooms(StructPlan_RuleWriteV2(brief, seed));
        brief.size = "small";
        const int small = countRooms(StructPlan_RuleWriteV2(brief, seed));
        brief.size = "medium";
        const int medium = countRooms(StructPlan_RuleWriteV2(brief, seed));
        brief.size = "large";
        const int large = countRooms(StructPlan_RuleWriteV2(brief, seed));
        EXPECT_EQ(small, tiny) << building << " " << culture << " " << storeys << " " << seed;
        EXPECT_EQ(medium, tiny + 2) << building << " " << culture << " " << storeys << " " << seed;
        EXPECT_EQ(large, tiny + 4) << building << " " << culture << " " << storeys << " " << seed;
      }
    }
  }
}

TEST(StructPlanRules, RuleWriteV2HonoursBriefRoof) {
  const auto countRoofLines = [](const std::string& text) {
    int n = 0;
    size_t pos = 0;
    while ((pos = text.find("roof ", pos)) != std::string::npos) { ++n; pos += 5; }
    return n;
  };
  const auto makeBrief = [](const std::string& roof) {
    SiteBrief brief;
    brief.building = "cottage";
    brief.culture = "medieval";
    brief.size = "small";
    brief.storeys = 1;
    brief.roof = roof;
    return brief;
  };
  {
    const std::string out = StructPlan_RuleWriteV2(makeBrief("gable"), 3);
    EXPECT_NE(out.find("roof gable\n"), std::string::npos) << out;
    EXPECT_EQ(countRoofLines(out), 1) << out;
  }
  {
    const std::string out = StructPlan_RuleWriteV2(makeBrief("dome"), 3);
    EXPECT_EQ(out.find("roof dome"), std::string::npos) << out;
    EXPECT_EQ(countRoofLines(out), 1) << out;
  }
  {
    const std::string out = StructPlan_RuleWriteV2(makeBrief(""), 3);
    EXPECT_EQ(countRoofLines(out), 1) << out;
  }
}

#endif // RAYLIBGAME_UNIT_TESTS

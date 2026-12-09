#include "gear.h"
#include "itemdata.h"

#include <cstdlib>

float GearMods::get(const std::string& id) const {
    const auto it = v.find(id);
    return it == v.end() ? 0.0f : it->second;
}

const char* Gear_RarityName(int rarity) {
    if (rarity < 0) rarity = 0;
    if (rarity >= GearTune::kRarities) rarity = GearTune::kRarities - 1;
    static const char* names[GearTune::kRarities] = { "Common", "Uncommon", "Rare", "Epic", "Mythic", "Ancient" };
    return names[rarity];
}

unsigned Gear_RarityColour(int rarity) {
    if (rarity < 0) rarity = 0;
    if (rarity >= GearTune::kRarities) rarity = GearTune::kRarities - 1;
    return GearTune::kColour[rarity];
}

int Gear_RarityOf(const std::string& data) {
    const std::string v = ItemData::Get(data, "r");
    if (v.empty()) return 0;
    char* end = nullptr;
    const long n = strtol(v.c_str(), &end, 10);
    if (!end || *end != '\0' || n < 0 || n >= GearTune::kRarities) return 0;
    return (int)n;
}

std::vector<GearAffix> Gear_AffixesOf(const std::string& data) {
    std::vector<GearAffix> out;
    const std::string v = ItemData::Get(data, "a");
    std::vector<std::string> seen;
    size_t pos = 0;
    while (pos <= v.size()) {
        const size_t comma = v.find(',', pos);
        const std::string entry = v.substr(pos, comma == std::string::npos ? std::string::npos : comma - pos);
        const size_t colon = entry.find(':');
        if (colon != std::string::npos && entry.find(':', colon + 1) == std::string::npos) {
            const std::string id = entry.substr(0, colon);
            const std::string number = entry.substr(colon + 1);
            bool duplicate = false;
            for (const std::string& old : seen) if (old == id) duplicate = true;
            if (!id.empty() && !number.empty() && !duplicate) {
                char* end = nullptr;
                const long milli = strtol(number.c_str(), &end, 10);
                if (end && *end == '\0' && milli >= 0) {
                    out.push_back({ id, (int)milli });
                    seen.push_back(id);
                }
            }
        }
        if (comma == std::string::npos) break;
        pos = comma + 1;
    }
    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3351): rarity and affixes of an item copy ----
#include "unit_helpers.h"

TEST(Gear, RarityKeys) {
    EXPECT_EQ(Gear_RarityOf(""), 0);
    EXPECT_EQ(Gear_RarityOf("r=2"), 2);
    EXPECT_EQ(Gear_RarityOf("q=100;r=5"), 5);
    EXPECT_EQ(Gear_RarityOf("r=9"), 0);
    EXPECT_EQ(Gear_RarityOf("r=x"), 0);
    EXPECT_EQ(Gear_RarityOf("r=-1"), 0);
}

TEST(Gear, AffixesReadSafely) {
    const std::vector<GearAffix> affixes = Gear_AffixesOf("a=dmg_pct:111,bogus:5,durability:x,dmg_pct:50");
    ASSERT_EQ(affixes.size(), 2u);
    EXPECT_EQ(affixes[0].id, "dmg_pct");
    EXPECT_EQ(affixes[0].milli, 111);
    EXPECT_EQ(affixes[1].id, "bogus");
    EXPECT_EQ(affixes[1].milli, 5);
    EXPECT_TRUE(Gear_AffixesOf("").empty());
    EXPECT_TRUE(Gear_AffixesOf("a=:5,x:,y:-3,z").empty());
}

TEST(Gear, RarityNamesAndColours) {
    const char* names[] = { "Common", "Uncommon", "Rare", "Epic", "Mythic", "Ancient" };
    unsigned colours[] = { 0xAAAAAA, 0x5AC85A, 0x508CF0, 0xAA5ADC, 0xF09628, 0xE63C3C };
    for (int i = 0; i < GearTune::kRarities; ++i) {
        EXPECT_STREQ(Gear_RarityName(i), names[i]);
        EXPECT_EQ(Gear_RarityColour(i), colours[i]);
    }
    EXPECT_STREQ(Gear_RarityName(9), names[5]);
    EXPECT_EQ(Gear_RarityColour(9), colours[5]);
    EXPECT_STREQ(Gear_RarityName(-1), names[0]);
    EXPECT_EQ(Gear_RarityColour(-1), colours[0]);
    int sum = 0;
    for (int i = 0; i < GearTune::kRarities; ++i) sum += GearTune::kCount[i];
    EXPECT_EQ(sum, 0 + 1 + 2 + 3 + 4 + 4);
}
#endif

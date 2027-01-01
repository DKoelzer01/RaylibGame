#include "townboard.h"

#include <string>
#include <vector>

std::vector<TownQuestOffer> TownBoard_Offers(const TownSite& site, int tier, bool escortAvailable) {
    const char* key = Town_RegionKey(site.biome);
    if (!key || !*key) return {}; // out-of-range biome: no town, no offers
    // townquests.txt lists regions in lowercase, but Town_RegionKey is capitalized:
    // lowercase the key (ASCII only) so region-limited templates match.
    std::string region(key);
    for (char& c : region) if (c >= 'A' && c <= 'Z') c = char(c - 'A' + 'a');
    // One town per biome: the identifier depends only on the biome, so every peer
    // derives the same town name from the same TownSite.
    const std::string town = std::string("town_") + region;
    return TownQuests_Offers(town, tier, region, (uint64_t)site.seed, escortAvailable);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
TownSite MakeSite(int biome, uint32_t seed) {
    TownSite site{};
    site.biome = biome;
    site.seed = seed;
    site.folkCount = 5;
    return site;
}
bool SameOffers(const std::vector<TownQuestOffer>& a, const std::vector<TownQuestOffer>& b) {
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) {
        if (a[i].quest.id != b[i].quest.id || a[i].quest.kind != b[i].quest.kind ||
            a[i].quest.title != b[i].quest.title || a[i].quest.target != b[i].quest.target ||
            a[i].quest.count != b[i].quest.count || a[i].quest.item != b[i].quest.item ||
            a[i].quest.itemCount != b[i].quest.itemCount || a[i].quest.copper != b[i].quest.copper ||
            a[i].quest.tier != b[i].quest.tier || a[i].deferred != b[i].deferred ||
            a[i].deferReason != b[i].deferReason) return false;
    }
    return true;
}
} // namespace

TEST(TownBoard, SameSiteSameOffersTwice) {
    const TownSite site = MakeSite(5, 42); // Forest
    const auto a = TownBoard_Offers(site, 2, false);
    const auto b = TownBoard_Offers(site, 2, false);
    ASSERT_FALSE(a.empty());
    EXPECT_TRUE(SameOffers(a, b));
}

TEST(TownBoard, DifferentBiomeAndSeedDiffer) {
    const auto a = TownBoard_Offers(MakeSite(5, 42), 2, false);  // Forest
    const auto b = TownBoard_Offers(MakeSite(11, 7), 2, false); // Polar, different seed
    ASSERT_FALSE(a.empty());
    ASSERT_FALSE(b.empty());
    EXPECT_FALSE(SameOffers(a, b));
    bool anyIdDiffers = false;
    for (const auto& o : a) for (const auto& p : b) if (o.quest.id != p.quest.id) anyIdDiffers = true;
    EXPECT_TRUE(anyIdDiffers);
}

TEST(TownBoard, RegionTemplatesReachTheirBiomes) {
    bool forestSawEscort = false;
    for (uint32_t seed = 0; seed < 10; ++seed) {
        for (const auto& o : TownBoard_Offers(MakeSite(5, seed), 5, true)) { // Forest
            if (o.quest.kind == "escort" && !o.deferred &&
                o.quest.id.size() >= 15 && o.quest.id.compare(o.quest.id.size() - 15, 15, "_escort_caravan") == 0)
                forestSawEscort = true;
        }
        for (const auto& o : TownBoard_Offers(MakeSite(11, seed), 5, true)) { // Polar
            EXPECT_NE(o.quest.kind, "escort");
        }
    }
    EXPECT_TRUE(forestSawEscort);
}

TEST(TownBoard, OutOfRangeBiomeHasNoOffers) {
    EXPECT_TRUE(TownBoard_Offers(MakeSite(-1, 42), 2, true).empty());
    EXPECT_TRUE(TownBoard_Offers(MakeSite(12, 42), 2, true).empty());
}
#endif

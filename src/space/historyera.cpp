#include "historyera.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <queue>
#include <vector>

namespace {

uint64_t Mix64(uint64_t z) {
  z += 0x9E3779B97F4A7C15ull;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  return z ^ (z >> 31);
}

}  // namespace

uint32_t History_Roll(uint64_t seed, int32_t tick, uint32_t entity, uint32_t rule) {
  uint64_t z = seed;
  z = Mix64(z ^ static_cast<uint64_t>(tick + 1) * 0x9E3779B97F4A7C15ull);
  z = Mix64(z ^ static_cast<uint64_t>(entity + 1) * 0xBF58476D1CE4E5B9ull);
  z = Mix64(z ^ static_cast<uint64_t>(rule + 1) * 0x94D049BB133111EBull);
  return static_cast<uint32_t>(z);
}

void History_RunEraA(HistoryDb& db, uint64_t seed) {
  // Land is biome != 0; ocean regions never get sites.
  std::vector<uint32_t> land;
  for (uint32_t i = 0; i < db.RegionCount(); ++i) {
    const HistoryRegion* region = db.Region(i);
    if (region != nullptr && region->biome != 0) land.push_back(i);
  }
  if (land.empty()) return;

  // Fertile first so the best land seeds the cultures; id breaks ties.
  std::sort(land.begin(), land.end(), [&db](uint32_t a, uint32_t b) {
    const int32_t fa = db.Region(a)->fertility;
    const int32_t fb = db.Region(b)->fertility;
    if (fa != fb) return fa > fb;
    return a < b;
  });

  const uint32_t landCount = static_cast<uint32_t>(land.size());
  int32_t target = static_cast<int32_t>(landCount / 3u);
  if (target < 20) target = std::min<int32_t>(20, static_cast<int32_t>(landCount));
  if (target > 120) target = 120;

  const uint32_t numCultures =
      (landCount >= 60 && History_Roll(seed, 0, 0, 1) % 2 == 0) ? 2u : 1u;

  // BFS from the seed claims; a claim inherits the culture of the region
  // that reached it, so each culture expands contiguously.
  std::vector<int32_t> cultureByRegion(db.RegionCount(), -1);
  std::vector<uint32_t> claimOrder;
  claimOrder.reserve(static_cast<size_t>(target));
  std::queue<uint32_t> pending;
  for (uint32_t c = 0; c < numCultures && c < land.size(); ++c) {
    cultureByRegion[land[c]] = static_cast<int32_t>(c);
    claimOrder.push_back(land[c]);
    pending.push(land[c]);
  }
  // Ocean regions break the ring into segments, so when the queue drains
  // before target, restart from the next unclaimed sorted region.
  uint32_t nextSeed = numCultures;
  while (static_cast<int32_t>(claimOrder.size()) < target) {
    if (pending.empty()) {
      while (nextSeed < land.size() && cultureByRegion[land[nextSeed]] != -1) ++nextSeed;
      if (nextSeed >= land.size()) break;
      cultureByRegion[land[nextSeed]] = static_cast<int32_t>(nextSeed % numCultures);
      claimOrder.push_back(land[nextSeed]);
      pending.push(land[nextSeed]);
      ++nextSeed;
      continue;
    }
    const uint32_t current = pending.front();
    pending.pop();
    const int32_t culture = cultureByRegion[current];
    for (const HistoryNeighbour& nb : db.Region(current)->neighbours) {
      if (static_cast<int32_t>(claimOrder.size()) >= target) break;
      if (nb.region >= db.RegionCount()) continue;
      const HistoryRegion* neighbour = db.Region(nb.region);
      if (neighbour == nullptr || neighbour->biome == 0) continue;
      if (cultureByRegion[nb.region] != -1) continue;
      cultureByRegion[nb.region] = culture;
      claimOrder.push_back(nb.region);
      pending.push(nb.region);
    }
  }

  const int32_t fallDate = -600 - static_cast<int32_t>(History_Roll(seed, 0, 0, 99) % 31) * 10;

  // First claim of each culture, in claim order, becomes its faction capital.
  std::vector<uint32_t> firstClaim(numCultures, kHistNone);
  for (uint32_t k = 0; k < claimOrder.size(); ++k) {
    const int32_t culture = cultureByRegion[claimOrder[k]];
    if (culture >= 0 && firstClaim[static_cast<size_t>(culture)] == kHistNone) {
      firstClaim[static_cast<size_t>(culture)] = k;
    }
  }

  // Cultures first, then one faction per culture, so ids are stable.
  for (uint32_t c = 0; c < numCultures; ++c) {
    HistoryCulture culture;
    culture.nameGenerator = c;
    culture.values[0] = 70 + static_cast<int32_t>(History_Roll(seed, 0, c, 2) % 30);
    culture.values[1] = 70 + static_cast<int32_t>(History_Roll(seed, 0, c, 3) % 30);
    culture.era = 0;
    db.AddCulture(culture);
  }
  const uint32_t siteBase = static_cast<uint32_t>(db.SiteCount());
  const uint32_t factionBase = static_cast<uint32_t>(db.FactionCount());
  for (uint32_t c = 0; c < numCultures; ++c) {
    HistoryFaction faction;
    faction.culture = c;
    faction.kind = 0;
    faction.capitalSite =
        firstClaim[c] == kHistNone ? kHistNone : siteBase + firstClaim[c];
    faction.goals[0] = 1;
    faction.wealth = 10 + static_cast<int32_t>(History_Roll(seed, 0, c, 4) % 90);
    faction.strength = 10 + static_cast<int32_t>(History_Roll(seed, 0, c, 5) % 90);
    db.AddFaction(faction);
  }

  const int32_t targetCount = static_cast<int32_t>(claimOrder.size());
  std::vector<uint32_t> siteIds;
  siteIds.reserve(claimOrder.size());
  std::vector<HistorySite> builtSites;
  builtSites.reserve(claimOrder.size());
  for (int32_t k = 0; k < targetCount; ++k) {
    const uint32_t regionId = claimOrder[static_cast<size_t>(k)];
    const int32_t culture = cultureByRegion[regionId];
    HistorySite site;
    site.region = regionId;
    site.kind = History_Roll(seed, 0, regionId, 7) % 4 == 0 ? kHistSiteTemple : kHistSiteTown;
    site.ownerFaction = factionBase + static_cast<uint32_t>(culture);
    site.population = 10 + static_cast<int32_t>(History_Roll(seed, 0, regionId, 8) % 90);
    site.prosperity = static_cast<int32_t>(History_Roll(seed, 0, regionId, 9) % 100);
    site.founded = targetCount <= 1 ? -1500 : -1500 + (k * (fallDate + 1490)) / (targetCount - 1);
    site.ruined = true;
    site.era = 0;
    builtSites.push_back(site);
  }
  for (const HistorySite& site : builtSites) siteIds.push_back(db.AddSite(site));

  // Founding facts in claim order, then the fall, then a ruin per site.
  for (size_t k = 0; k < builtSites.size(); ++k) {
    HistoryFact fact;
    fact.date = builtSites[k].founded;
    fact.kind = builtSites[k].kind == kHistSiteTemple ? kHistFactTempleFounding : kHistFactFounding;
    fact.actors[0] = builtSites[k].ownerFaction;
    fact.site = siteIds[k];
    fact.region = builtSites[k].region;
    fact.era = 0;
    fact.flags = builtSites[k].kind == kHistSiteTemple ? kHistFactLegend : 0;
    db.AddFact(fact);
  }
  HistoryFact fall;
  fall.date = fallDate;
  fall.kind = History_Roll(seed, 0, 0, 98) % 2 ? kHistFactWar : kHistFactDisaster;
  fall.actors[0] = factionBase;
  fall.era = 0;
  fall.flags = kHistFactLegend;
  fall.magnitude = 50;
  const uint32_t fallFactId = db.AddFact(fall);
  for (size_t k = 0; k < builtSites.size(); ++k) {
    HistoryFact fact;
    fact.date = fallDate;
    fact.kind = kHistFactRuin;
    fact.actors[0] = builtSites[k].ownerFaction;
    fact.site = siteIds[k];
    fact.region = builtSites[k].region;
    fact.causeFact = fallFactId;
    fact.era = 0;
    fact.flags = kHistFactLegend;
    db.AddFact(fact);
  }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

HistoryDb BuildEraATestDb() {
  HistoryDb db;
  for (uint32_t i = 0; i < 300; ++i) {
    HistoryRegion region;
    region.biome = i % 5 == 4 ? 0 : 1;
    region.fertility = static_cast<int32_t>((i * 37u) % 101u);
    region.neighbours = {{(i + 299u) % 300u, 1}, {(i + 1u) % 300u, 1}};
    db.AddRegion(region);
  }
  return db;
}

}  // namespace

TEST(HistoryEraA, DeterministicSameSeedDifferentSeedDiffers) {
  HistoryDb a = BuildEraATestDb();
  History_RunEraA(a, 1);
  HistoryDb b = BuildEraATestDb();
  History_RunEraA(b, 1);
  EXPECT_EQ(a.ContentHash(), b.ContentHash());
  HistoryDb c = BuildEraATestDb();
  History_RunEraA(c, 2);
  EXPECT_NE(a.ContentHash(), c.ContentHash());
}

TEST(HistoryEraA, SitesOnLandRuinedUniqueRegion) {
  HistoryDb db = BuildEraATestDb();
  History_RunEraA(db, 7);
  ASSERT_GE(db.SiteCount(), 20u);
  ASSERT_LE(db.SiteCount(), 120u);
  std::vector<uint32_t> seen;
  for (uint32_t i = 0; i < db.SiteCount(); ++i) {
    const HistorySite* site = db.Site(i);
    ASSERT_NE(site, nullptr);
    ASSERT_NE(db.Region(site->region), nullptr);
    EXPECT_NE(db.Region(site->region)->biome, 0);
    EXPECT_TRUE(site->ruined);
    EXPECT_EQ(site->era, 0);
    EXPECT_EQ(std::find(seen.begin(), seen.end(), site->region), seen.end());
    seen.push_back(site->region);
  }
}

TEST(HistoryEraA, NoLandAddsNothing) {
  HistoryDb db;
  for (uint32_t i = 0; i < 10; ++i) {
    HistoryRegion region;
    region.biome = 0;
    db.AddRegion(region);
  }
  History_RunEraA(db, 1);
  EXPECT_EQ(db.CultureCount(), 0u);
  EXPECT_EQ(db.FactionCount(), 0u);
  EXPECT_EQ(db.SiteCount(), 0u);
  EXPECT_EQ(db.FigureCount(), 0u);
  EXPECT_EQ(db.FactCount(), 0u);
}

TEST(HistoryEraA, FactDatesAndCauses) {
  HistoryDb db = BuildEraATestDb();
  History_RunEraA(db, 7);
  bool hasLegendFall = false;
  for (uint32_t i = 0; i < db.FactCount(); ++i) {
    const HistoryFact* fact = db.Fact(i);
    ASSERT_NE(fact, nullptr);
    if (fact->kind == kHistFactFounding || fact->kind == kHistFactTempleFounding) {
      EXPECT_GE(fact->date, -1500);
    }
    if (fact->kind == kHistFactRuin) {
      EXPECT_LE(fact->date, -600);
      EXPECT_NE(fact->causeFact, kHistNone);
      const HistoryFact* cause = db.Fact(fact->causeFact);
      ASSERT_NE(cause, nullptr);
      EXPECT_LE(cause->date, -600);
      EXPECT_TRUE(fact->flags & kHistFactLegend);
    }
    if (fact->kind == kHistFactTempleFounding) {
      EXPECT_TRUE(fact->flags & kHistFactLegend);
    }
    if ((fact->kind == kHistFactDisaster || fact->kind == kHistFactWar) &&
        (fact->flags & kHistFactLegend)) {
      hasLegendFall = true;
    }
  }
  EXPECT_TRUE(hasLegendFall);
  for (uint32_t i = 0; i < db.SiteCount(); ++i) {
    const HistorySite* site = db.Site(i);
    ASSERT_NE(site, nullptr);
    bool hasRuin = false;
    for (uint32_t j = 0; j < db.FactCount(); ++j) {
      const HistoryFact* fact = db.Fact(j);
      if (fact != nullptr && fact->kind == kHistFactRuin && fact->site == i) {
        hasRuin = true;
      }
    }
    EXPECT_TRUE(hasRuin);
  }
}

TEST(HistoryEraA, SiteCountInBoundsOverFiftySeeds) {
  for (uint32_t seed = 0; seed < 50; ++seed) {
    HistoryDb db = BuildEraATestDb();
    History_RunEraA(db, seed);
    EXPECT_GE(db.SiteCount(), 20u) << "seed " << seed;
    EXPECT_LE(db.SiteCount(), 120u) << "seed " << seed;
    EXPECT_TRUE(db.CultureCount() == 1u || db.CultureCount() == 2u) << "seed " << seed;
    for (uint32_t i = 0; i < db.CultureCount(); ++i) {
      const HistoryCulture* culture = db.Culture(i);
      ASSERT_NE(culture, nullptr);
      EXPECT_EQ(culture->era, 0);
      EXPECT_GE(culture->values[0], 70);
      EXPECT_GE(culture->values[1], 70);
    }
  }
}
#endif  // RAYLIBGAME_UNIT_TESTS

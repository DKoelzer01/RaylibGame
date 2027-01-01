#include "historydb.h"

namespace {

void HashByte(uint64_t& h, uint8_t b) {
  h ^= static_cast<uint64_t>(b);
  h *= 1099511628211ull;
}

void HashU32(uint64_t& h, uint32_t v) {
  // Little-endian byte-by-byte so the hash is platform independent.
  for (int i = 0; i < 4; ++i) {
    HashByte(h, static_cast<uint8_t>((v >> (8 * i)) & 0xffu));
  }
}

void HashI32(uint64_t& h, int32_t v) {
  HashU32(h, static_cast<uint32_t>(v));
}

void HashBool(uint64_t& h, bool v) { HashByte(h, v ? 1u : 0u); }

}  // namespace

uint32_t HistoryDb::AddRegion(const HistoryRegion& region) {
  regions_.push_back(region);
  return static_cast<uint32_t>(regions_.size() - 1);
}

const HistoryRegion* HistoryDb::Region(uint32_t id) const {
  if (id >= regions_.size()) return nullptr;
  return &regions_[id];
}

uint32_t HistoryDb::AddCulture(const HistoryCulture& culture) {
  cultures_.push_back(culture);
  return static_cast<uint32_t>(cultures_.size() - 1);
}

uint32_t HistoryDb::AddFaction(const HistoryFaction& faction) {
  factions_.push_back(faction);
  return static_cast<uint32_t>(factions_.size() - 1);
}

uint32_t HistoryDb::AddSite(const HistorySite& site) {
  sites_.push_back(site);
  return static_cast<uint32_t>(sites_.size() - 1);
}

uint32_t HistoryDb::AddFigure(const HistoryFigure& figure) {
  figures_.push_back(figure);
  return static_cast<uint32_t>(figures_.size() - 1);
}

uint32_t HistoryDb::AddFact(const HistoryFact& f) {
  // Caller-supplied id is ignored: the id is the stable append index.
  HistoryFact copy = f;
  copy.id = static_cast<uint32_t>(facts_.size());
  facts_.push_back(copy);
  factTombstones_.push_back(0);
  return copy.id;
}

const HistoryCulture* HistoryDb::Culture(uint32_t id) const {
  if (id >= cultures_.size()) return nullptr;
  return &cultures_[id];
}

const HistoryFaction* HistoryDb::Faction(uint32_t id) const {
  if (id >= factions_.size()) return nullptr;
  return &factions_[id];
}

const HistorySite* HistoryDb::Site(uint32_t id) const {
  if (id >= sites_.size()) return nullptr;
  return &sites_[id];
}

const HistoryFigure* HistoryDb::Figure(uint32_t id) const {
  if (id >= figures_.size()) return nullptr;
  return &figures_[id];
}

const HistoryFact* HistoryDb::Fact(uint32_t id) const {
  if (id >= facts_.size()) return nullptr;
  if (factTombstones_[id] != 0) return nullptr;
  return &facts_[id];
}

bool HistoryDb::PruneFact(uint32_t id) {
  // Tombstone only: never erase or renumber, so ids stay stable.
  if (id >= facts_.size()) return false;
  if (factTombstones_[id] != 0) return false;
  factTombstones_[id] = 1;
  return true;
}

size_t HistoryDb::RegionCount() const { return regions_.size(); }
size_t HistoryDb::CultureCount() const { return cultures_.size(); }
size_t HistoryDb::FactionCount() const { return factions_.size(); }
size_t HistoryDb::SiteCount() const { return sites_.size(); }
size_t HistoryDb::FigureCount() const { return figures_.size(); }
size_t HistoryDb::FactCount() const { return facts_.size(); }  // Includes tombstones.

uint64_t HistoryDb::ContentHash() const {
  // FNV-1a 64 over all entities in fixed order: regions, cultures, factions,
  // sites, figures, facts. Fields in struct declaration order.
  uint64_t h = 14695981039346656037ull;
  HashU32(h, static_cast<uint32_t>(regions_.size()));
  for (const HistoryRegion& region : regions_) {
    HashU32(h, region.face);
    HashI32(h, region.cellX);
    HashI32(h, region.cellY);
    HashI32(h, region.biome);
    HashI32(h, region.meanHeight);
    HashI32(h, region.slopeClass);
    HashBool(h, region.coast);
    HashI32(h, region.riverSize);
    HashI32(h, region.oreHint);
    HashI32(h, region.fertility);
    HashU32(h, static_cast<uint32_t>(region.neighbours.size()));
    for (const HistoryNeighbour& neighbour : region.neighbours) {
      HashU32(h, neighbour.region);
      HashI32(h, neighbour.travelCost);
    }
  }
  HashU32(h, static_cast<uint32_t>(cultures_.size()));
  for (const HistoryCulture& culture : cultures_) {
    HashU32(h, culture.nameGenerator);
    for (int32_t v : culture.values) HashI32(h, v);
    HashU32(h, culture.religion);
    HashU32(h, culture.lawTable);
    HashU32(h, culture.buildingStyle);
    HashI32(h, culture.era);
  }
  HashU32(h, static_cast<uint32_t>(factions_.size()));
  for (const HistoryFaction& faction : factions_) {
    HashU32(h, faction.culture);
    HashI32(h, faction.kind);
    HashU32(h, faction.capitalSite);
    HashU32(h, faction.leaderFigure);
    for (int32_t v : faction.goals) HashI32(h, v);
    HashU32(h, static_cast<uint32_t>(faction.relations.size()));
    for (const HistoryRelation& relation : faction.relations) {
      HashU32(h, relation.other);
      HashI32(h, relation.value);
    }
    HashU32(h, static_cast<uint32_t>(faction.grievanceFacts.size()));
    for (uint32_t fact : faction.grievanceFacts) HashU32(h, fact);
    HashI32(h, faction.wealth);
    HashI32(h, faction.strength);
  }
  HashU32(h, static_cast<uint32_t>(sites_.size()));
  for (const HistorySite& site : sites_) {
    HashU32(h, site.region);
    HashI32(h, site.kind);
    HashU32(h, site.ownerFaction);
    HashI32(h, site.population);
    HashI32(h, site.prosperity);
    HashI32(h, site.defence);
    for (int32_t v : site.stock) HashI32(h, v);
    HashI32(h, site.founded);
    HashBool(h, site.ruined);
    HashI32(h, site.era);
  }
  HashU32(h, static_cast<uint32_t>(figures_.size()));
  for (const HistoryFigure& figure : figures_) {
    HashU32(h, figure.culture);
    HashU32(h, figure.faction);
    HashI32(h, figure.born);
    HashI32(h, figure.died);
    HashI32(h, figure.role);
    for (int32_t v : figure.traits) HashI32(h, v);
    HashBool(h, figure.notable);
  }
  HashU32(h, static_cast<uint32_t>(facts_.size()));
  for (size_t i = 0; i < facts_.size(); ++i) {
    const HistoryFact& fact = facts_[i];
    HashBool(h, factTombstones_[i] != 0);
    HashU32(h, fact.id);
    HashI32(h, fact.date);
    HashI32(h, fact.kind);
    for (uint32_t actor : fact.actors) HashU32(h, actor);
    HashU32(h, fact.site);
    HashU32(h, fact.region);
    HashU32(h, fact.object);
    HashI32(h, fact.magnitude);
    HashU32(h, fact.causeFact);
    HashI32(h, fact.era);
    HashU32(h, fact.flags);
  }
  return h;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(HistoryDb, RegionIdsAreStableAndLookupWorks) {
  HistoryDb db;
  HistoryRegion first;
  first.face = 0;
  first.fertility = 7;
  first.neighbours.push_back(HistoryNeighbour{1, 3});
  HistoryRegion second;
  second.face = 1;
  second.fertility = 4;
  EXPECT_EQ(db.AddRegion(first), 0u);
  EXPECT_EQ(db.AddRegion(second), 1u);
  EXPECT_EQ(db.RegionCount(), 2u);
  const HistoryRegion* storedFirst = db.Region(0);
  ASSERT_NE(storedFirst, nullptr);
  EXPECT_EQ(storedFirst->fertility, 7);
  ASSERT_EQ(storedFirst->neighbours.size(), 1u);
  EXPECT_EQ(storedFirst->neighbours[0].region, 1u);
  EXPECT_EQ(storedFirst->neighbours[0].travelCost, 3);
  const HistoryRegion* storedSecond = db.Region(1);
  ASSERT_NE(storedSecond, nullptr);
  EXPECT_EQ(storedSecond->fertility, 4);
  EXPECT_EQ(db.Region(99), nullptr);
}

TEST(HistoryDb, RegionHashIsDeterministic) {
  auto MakeDb = [](int32_t travelCost) {
    HistoryDb db;
    HistoryRegion first;
    first.face = 0;
    first.fertility = 7;
    first.neighbours.push_back(HistoryNeighbour{1, travelCost});
    HistoryRegion second;
    second.face = 1;
    second.fertility = 4;
    db.AddRegion(first);
    db.AddRegion(second);
    return db;
  };
  HistoryDb a = MakeDb(3);
  HistoryDb b = MakeDb(3);
  EXPECT_EQ(a.ContentHash(), b.ContentHash());
  HistoryDb changed = MakeDb(4);
  EXPECT_NE(a.ContentHash(), changed.ContentHash());
}

TEST(HistoryDb, AddAndLookupEveryEntity) {
  HistoryDb db;
  HistoryCulture culture;
  culture.nameGenerator = 11;
  culture.values[0] = -2; culture.values[5] = 9;
  culture.religion = 3; culture.lawTable = 4; culture.buildingStyle = 5; culture.era = 6;
  HistoryFaction faction;
  faction.culture = 0; faction.kind = 2; faction.capitalSite = 1; faction.leaderFigure = 2;
  faction.goals[1] = -3; faction.relations.push_back(HistoryRelation{1, 7});
  faction.grievanceFacts.push_back(2); faction.wealth = 10; faction.strength = 20;
  HistorySite site;
  site.region = 1; site.kind = 3; site.ownerFaction = 0; site.population = 100;
  site.prosperity = 40; site.defence = 9; site.stock[4] = 77; site.founded = 50;
  site.ruined = true; site.era = 2;
  HistoryFigure figure;
  figure.culture = 0; figure.faction = 0; figure.born = 10; figure.died = 80;
  figure.role = 4; figure.traits[3] = -1; figure.notable = true;
  HistoryFact fact;
  fact.id = 99; fact.date = 33; fact.kind = 5; fact.actors[2] = 6; fact.site = 1;
  fact.region = 1; fact.object = 8; fact.magnitude = -4; fact.causeFact = 0;
  fact.era = 1; fact.flags = kHistFactSecret;
  EXPECT_EQ(db.AddCulture(culture), 0u);
  EXPECT_EQ(db.AddFaction(faction), 0u);
  EXPECT_EQ(db.AddSite(site), 0u);
  EXPECT_EQ(db.AddFigure(figure), 0u);
  EXPECT_EQ(db.AddFact(fact), 0u);
  EXPECT_EQ(db.CultureCount(), 1u); EXPECT_EQ(db.FactionCount(), 1u);
  EXPECT_EQ(db.SiteCount(), 1u); EXPECT_EQ(db.FigureCount(), 1u);
  EXPECT_EQ(db.FactCount(), 1u);
  const HistoryCulture* c = db.Culture(0); ASSERT_NE(c, nullptr);
  EXPECT_EQ(c->nameGenerator, 11u); EXPECT_EQ(c->values[0], -2); EXPECT_EQ(c->values[5], 9);
  EXPECT_EQ(c->religion, 3u); EXPECT_EQ(c->era, 6);
  const HistoryFaction* f = db.Faction(0); ASSERT_NE(f, nullptr);
  EXPECT_EQ(f->kind, 2); EXPECT_EQ(f->goals[1], -3); EXPECT_EQ(f->wealth, 10); EXPECT_EQ(f->strength, 20);
  ASSERT_EQ(f->relations.size(), 1u); EXPECT_EQ(f->relations[0].value, 7);
  const HistorySite* s = db.Site(0); ASSERT_NE(s, nullptr);
  EXPECT_EQ(s->population, 100); EXPECT_EQ(s->stock[4], 77); EXPECT_TRUE(s->ruined);
  const HistoryFigure* fig = db.Figure(0); ASSERT_NE(fig, nullptr);
  EXPECT_EQ(fig->born, 10); EXPECT_EQ(fig->traits[3], -1); EXPECT_TRUE(fig->notable);
  const HistoryFact* stored = db.Fact(0); ASSERT_NE(stored, nullptr);
  EXPECT_EQ(stored->id, 0u); EXPECT_EQ(stored->date, 33); EXPECT_EQ(stored->actors[2], 6u);
  EXPECT_EQ(stored->flags, kHistFactSecret);
  EXPECT_EQ(db.Culture(7), nullptr);
}

TEST(HistoryDb, PrunedFactLeavesATombstoneAndIdsDoNotMove) {
  HistoryDb db;
  HistoryFact fact;
  for (int i = 0; i < 3; ++i) { fact.date = 10 + i; EXPECT_EQ(db.AddFact(fact), static_cast<uint32_t>(i)); }
  EXPECT_TRUE(db.PruneFact(1));
  EXPECT_FALSE(db.PruneFact(1));
  EXPECT_EQ(db.Fact(1), nullptr);
  EXPECT_EQ(db.FactCount(), 3u);
  EXPECT_EQ(db.AddFact(fact), 3u);
  ASSERT_NE(db.Fact(0), nullptr); EXPECT_EQ(db.Fact(0)->date, 10);
  ASSERT_NE(db.Fact(2), nullptr); EXPECT_EQ(db.Fact(2)->date, 12);
  EXPECT_EQ(db.FactCount(), 4u);
}

TEST(HistoryDb, HashCoversAllEntitiesAndPruning) {
  auto MakeDb = []() {
    HistoryDb db;
    HistoryRegion region; region.face = 2; region.fertility = 5; db.AddRegion(region);
    HistoryCulture culture; culture.nameGenerator = 1; culture.values[0] = 3; db.AddCulture(culture);
    HistoryFaction faction; faction.kind = 1; faction.wealth = 9; db.AddFaction(faction);
    HistorySite site; site.population = 42; db.AddSite(site);
    HistoryFigure figure; figure.born = 7; db.AddFigure(figure);
    HistoryFact fact; fact.date = 20; fact.kind = 1; db.AddFact(fact);
    return db;
  };
  HistoryDb a = MakeDb();
  HistoryDb b = MakeDb();
  EXPECT_EQ(a.ContentHash(), b.ContentHash());
  EXPECT_TRUE(b.PruneFact(0));
  EXPECT_NE(a.ContentHash(), b.ContentHash());
}

static HistoryDb BuildSyntheticGraph(int32_t costToRegion2 = 7) {
  HistoryDb db;
  HistoryRegion r0;
  r0.fertility = 40; r0.coast = true;
  r0.neighbours.push_back(HistoryNeighbour{1, 4});
  HistoryRegion r1;
  r1.fertility = 55;
  r1.neighbours.push_back(HistoryNeighbour{0, 4});
  r1.neighbours.push_back(HistoryNeighbour{2, costToRegion2});
  HistoryRegion r2;
  r2.fertility = 30;
  r2.neighbours.push_back(HistoryNeighbour{1, 7});
  EXPECT_EQ(db.AddRegion(r0), 0u);
  EXPECT_EQ(db.AddRegion(r1), 1u);
  EXPECT_EQ(db.AddRegion(r2), 2u);
  HistoryCulture culture;
  culture.values[0] = 60; culture.values[1] = 20; culture.values[2] = 30;
  culture.values[3] = 80; culture.values[4] = 50; culture.values[5] = 40;
  culture.era = 2;
  EXPECT_EQ(db.AddCulture(culture), 0u);
  HistoryFaction faction;
  faction.culture = 0; faction.kind = 0; faction.capitalSite = 0; faction.leaderFigure = 0;
  faction.goals[0] = 1; faction.goals[1] = 2; faction.goals[2] = 3;
  faction.relations.push_back(HistoryRelation{1, -40});
  faction.wealth = 120; faction.strength = 55;
  EXPECT_EQ(db.AddFaction(faction), 0u);
  HistorySite site;
  site.region = 1; site.kind = 0; site.ownerFaction = 0; site.population = 900;
  site.stock[0] = 50; site.stock[1] = 30; site.stock[2] = 20; site.stock[3] = 10; site.stock[4] = 5;
  site.founded = 12;
  EXPECT_EQ(db.AddSite(site), 0u);
  HistoryFigure figure;
  figure.culture = 0; figure.faction = 0; figure.born = 3; figure.died = 0;
  figure.traits[0] = 70; figure.traits[1] = 40; figure.traits[2] = 50; figure.traits[3] = 60;
  figure.notable = true;
  EXPECT_EQ(db.AddFigure(figure), 0u);
  HistoryFact first;
  first.date = 12; first.kind = 1;
  first.actors[0] = 0; first.actors[1] = 1; first.actors[2] = 2;
  first.site = 0; first.region = 1; first.causeFact = kHistNone; first.flags = kHistFactPublic;
  EXPECT_EQ(db.AddFact(first), 0u);
  HistoryFact second;
  second.date = 15; second.kind = 2; second.causeFact = 0; second.flags = kHistFactLegend;
  EXPECT_EQ(db.AddFact(second), 1u);
  return db;
}

TEST(HistoryDb, SyntheticGraphRoundTrips) {
  HistoryDb db = BuildSyntheticGraph();
  EXPECT_EQ(db.RegionCount(), 3u);
  EXPECT_EQ(db.CultureCount(), 1u);
  EXPECT_EQ(db.FactionCount(), 1u);
  EXPECT_EQ(db.SiteCount(), 1u);
  EXPECT_EQ(db.FigureCount(), 1u);
  EXPECT_EQ(db.FactCount(), 2u);
  const HistoryRegion* r1 = db.Region(1);
  ASSERT_NE(r1, nullptr);
  EXPECT_EQ(r1->fertility, 55);
  ASSERT_EQ(r1->neighbours.size(), 2u);
  EXPECT_EQ(r1->neighbours[0].region, 0u);
  EXPECT_EQ(r1->neighbours[0].travelCost, 4);
  EXPECT_EQ(r1->neighbours[1].region, 2u);
  EXPECT_EQ(r1->neighbours[1].travelCost, 7);
  ASSERT_NE(db.Region(0), nullptr);
  EXPECT_TRUE(db.Region(0)->coast);
  EXPECT_FALSE(db.Region(1)->coast);
  const HistoryCulture* culture = db.Culture(0);
  ASSERT_NE(culture, nullptr);
  const int32_t expectedValues[6] = {60, 20, 30, 80, 50, 40};
  for (int i = 0; i < 6; ++i) EXPECT_EQ(culture->values[i], expectedValues[i]);
  EXPECT_EQ(culture->era, 2);
  const HistoryFaction* faction = db.Faction(0);
  ASSERT_NE(faction, nullptr);
  ASSERT_EQ(faction->relations.size(), 1u);
  EXPECT_EQ(faction->relations[0].other, 1u);
  EXPECT_EQ(faction->relations[0].value, -40);
  EXPECT_EQ(faction->wealth, 120);
  EXPECT_EQ(faction->strength, 55);
  const HistorySite* site = db.Site(0);
  ASSERT_NE(site, nullptr);
  const int32_t expectedStock[5] = {50, 30, 20, 10, 5};
  for (int i = 0; i < 5; ++i) EXPECT_EQ(site->stock[i], expectedStock[i]);
  EXPECT_EQ(site->population, 900);
  EXPECT_EQ(site->founded, 12);
  const HistoryFigure* figure = db.Figure(0);
  ASSERT_NE(figure, nullptr);
  const int32_t expectedTraits[4] = {70, 40, 50, 60};
  for (int i = 0; i < 4; ++i) EXPECT_EQ(figure->traits[i], expectedTraits[i]);
  EXPECT_TRUE(figure->notable);
  const HistoryFact* fact1 = db.Fact(1);
  ASSERT_NE(fact1, nullptr);
  EXPECT_EQ(fact1->causeFact, 0u);
  EXPECT_EQ(fact1->flags, kHistFactLegend);
  EXPECT_EQ(fact1->date, 15);
  EXPECT_EQ(fact1->kind, 2);
}

TEST(HistoryDb, IdenticalGraphsHashEqualAndCostChangeHashesDifferent) {
  HistoryDb a = BuildSyntheticGraph();
  HistoryDb b = BuildSyntheticGraph();
  EXPECT_EQ(a.ContentHash(), b.ContentHash());
  HistoryDb changed = BuildSyntheticGraph(8);
  EXPECT_NE(a.ContentHash(), changed.ContentHash());
}

TEST(HistoryDb, UnsetReferenceIsHistNone) {
  HistoryFact fact;
  EXPECT_EQ(fact.causeFact, kHistNone);
  EXPECT_EQ(fact.site, kHistNone);
  EXPECT_EQ(fact.region, kHistNone);
  EXPECT_EQ(fact.object, kHistNone);
  for (uint32_t actor : fact.actors) EXPECT_EQ(actor, kHistNone);
  HistoryFaction faction;
  EXPECT_EQ(faction.culture, kHistNone);
  EXPECT_EQ(faction.capitalSite, kHistNone);
  EXPECT_EQ(faction.leaderFigure, kHistNone);
  HistorySite site;
  EXPECT_EQ(site.region, kHistNone);
  EXPECT_EQ(site.ownerFaction, kHistNone);
  HistoryFigure figure;
  EXPECT_EQ(figure.culture, kHistNone);
  EXPECT_EQ(figure.faction, kHistNone);
  HistoryCulture culture;
  EXPECT_EQ(culture.religion, kHistNone);
}

TEST(HistoryDb, PruningAFactKeepsOtherIdsAndChangesHash) {
  HistoryDb db = BuildSyntheticGraph();
  const uint64_t hashBefore = db.ContentHash();
  ASSERT_NE(db.Fact(0), nullptr);
  const int32_t dateBefore = db.Fact(0)->date;
  EXPECT_TRUE(db.PruneFact(1));
  EXPECT_EQ(db.Fact(1), nullptr);
  ASSERT_NE(db.Fact(0), nullptr);
  EXPECT_EQ(db.Fact(0)->date, dateBefore);
  EXPECT_NE(db.ContentHash(), hashBefore);
}

TEST(HistoryDb, RelationsAndGrievancesAreNotInterchangeable) {
  auto MakeDb = [](bool relationForm) {
    HistoryDb db;
    HistoryFaction faction;
    if (relationForm) {
      faction.relations = {{1, 7}};
      faction.grievanceFacts = {};
    } else {
      faction.relations = {};
      faction.grievanceFacts = {1, 7};
    }
    db.AddFaction(faction);
    return db;
  };
  EXPECT_NE(MakeDb(true).ContentHash(), MakeDb(false).ContentHash());
}

TEST(HistoryDb, HashChangesWhenAnyFieldChanges) {
  auto BuildDb = [](int caseId) {
    HistoryDb db;
    HistoryRegion region;
    region.fertility = 5;
    region.neighbours.push_back(HistoryNeighbour{1, 4});
    if (caseId == 0) region.fertility = 6;
    if (caseId == 1) region.neighbours[0].region = 2;
    if (caseId == 2) region.neighbours[0].travelCost = 5;
    db.AddRegion(region);
    HistoryCulture culture;
    culture.values[0] = 3; culture.religion = 2; culture.era = 1;
    if (caseId == 3) culture.values[0] = 4;
    if (caseId == 4) culture.religion = 3;
    if (caseId == 5) culture.era = 2;
    db.AddCulture(culture);
    HistoryFaction faction;
    faction.kind = 1; faction.capitalSite = 0; faction.leaderFigure = 0;
    faction.goals[0] = 1;
    faction.relations.push_back(HistoryRelation{1, 7});
    faction.grievanceFacts = {3};
    faction.wealth = 9;
    if (caseId == 6) faction.kind = 2;
    if (caseId == 7) faction.capitalSite = 1;
    if (caseId == 8) faction.leaderFigure = 1;
    if (caseId == 9) faction.goals[0] = 2;
    if (caseId == 10) faction.relations[0].other = 2;
    if (caseId == 11) faction.relations[0].value = 8;
    if (caseId == 12) faction.grievanceFacts[0] = 4;
    if (caseId == 13) faction.wealth = 10;
    db.AddFaction(faction);
    HistorySite site;
    site.population = 42; site.stock[0] = 5; site.ruined = false;
    if (caseId == 14) site.population = 43;
    if (caseId == 15) site.stock[0] = 6;
    if (caseId == 16) site.ruined = true;
    db.AddSite(site);
    HistoryFigure figure;
    figure.born = 7; figure.traits[0] = 1; figure.notable = false;
    if (caseId == 17) figure.born = 8;
    if (caseId == 18) figure.traits[0] = 2;
    if (caseId == 19) figure.notable = true;
    db.AddFigure(figure);
    HistoryFact fact;
    fact.date = 20; fact.kind = 1; fact.actors[0] = 0; fact.site = 0;
    fact.causeFact = kHistNone;
    if (caseId == 20) fact.date = 21;
    if (caseId == 21) fact.actors[0] = 1;
    if (caseId == 22) fact.site = 1;
    if (caseId == 23) fact.causeFact = 0;
    db.AddFact(fact);
    return db;
  };
  const uint64_t baseHash = BuildDb(-1).ContentHash();
  for (int caseId = 0; caseId <= 23; ++caseId) {
    EXPECT_NE(BuildDb(caseId).ContentHash(), baseHash) << "case " << caseId;
  }
}

TEST(HistoryDb, SyntheticGraphGoldenHash) {
  EXPECT_EQ(BuildSyntheticGraph().ContentHash(), 14859219978009283509ull);
}

#endif  // RAYLIBGAME_UNIT_TESTS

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

size_t HistoryDb::RegionCount() const { return regions_.size(); }

uint64_t HistoryDb::ContentHash() const {
  // FNV-1a 64 over regions only in this chunk; later chunks extend it.
  uint64_t h = 14695981039346656037ull;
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
    for (const HistoryNeighbour& neighbour : region.neighbours) {
      HashU32(h, neighbour.region);
      HashI32(h, neighbour.travelCost);
    }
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

#endif  // RAYLIBGAME_UNIT_TESTS

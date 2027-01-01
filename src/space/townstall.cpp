#include "townstall.h"
#include <cstdint>
#include <string>
#include <vector>

namespace {
uint64_t Fnv1a(const uint64_t seed, const std::string& regionKey, const std::string& item) {
    uint64_t hash = 14695981039346656037ULL;
    auto mix = [&hash](unsigned char byte) {
        hash ^= byte;
        hash *= 1099511628211ULL;
    };
    for (int i = 0; i < 8; ++i) mix(static_cast<unsigned char>((seed >> (i * 8)) & 0xffULL));
    mix(0xff);
    for (char c : regionKey) mix(static_cast<unsigned char>(c));
    mix(0xff);
    for (char c : item) mix(static_cast<unsigned char>(c));
    return hash;
}
const TradeGoodsEntry* FindInStock(uint64_t seed, const char* regionKey, const TradeGoodsTable& table,
                                   const std::string& item) {
    for (const std::string& stocked : TownStall_Stock(seed, regionKey, table)) {
        if (stocked == item) return table.Find(item);
    }
    return nullptr;
}
}

std::vector<std::string> TownStall_Stock(uint64_t seed, const char* regionKey, const TradeGoodsTable& table) {
    const std::string region = regionKey != nullptr ? regionKey : "";
    std::vector<const TradeGoodsEntry*> eligible;
    for (const TradeGoodsEntry& e : table.goods) {
        if (e.tier == 1) eligible.push_back(&e);
    }
    if (eligible.empty() && !table.goods.empty()) {
        for (const TradeGoodsEntry& e : table.goods) eligible.push_back(&e);
    }
    std::vector<std::string> stock;
    for (const TradeGoodsEntry* e : eligible) {
        if (Fnv1a(seed, region, e->item) % 3 != 0) stock.push_back(e->item);
    }
    if (stock.empty() && !eligible.empty()) stock.push_back(eligible.front()->item);
    return stock;
}

int64_t TownStall_SellUnitPrice(uint64_t seed, const char* regionKey, const TradeGoodsTable& table,
                                const std::string& item) {
    const TradeGoodsEntry* entry = FindInStock(seed, regionKey, table, item);
    return entry != nullptr ? entry->buyCopper : 0;
}

int64_t TownStall_BuyUnitPrice(uint64_t seed, const char* regionKey, const TradeGoodsTable& table,
                               const std::string& item) {
    const TradeGoodsEntry* entry = FindInStock(seed, regionKey, table, item);
    return entry != nullptr ? TradeGoods_SellCopper(*entry) : 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
TradeGoodsTable MakeTownStallTable() {
    const int64_t prices[] = {4, 10, 120, 7, 99, 50, 33, 200, 8, 16, 64, 31};
    TradeGoodsTable table;
    for (int i = 0; i < 12; ++i) {
        table.goods.push_back({"item_" + std::to_string(i), 1, prices[i], 10});
    }
    table.goods.push_back({"tier2_a", 2, 500, 10});
    table.goods.push_back({"tier2_b", 2, 600, 10});
    return table;
}
}

TEST(TownStall, Deterministic) {
    const TradeGoodsTable table = MakeTownStallTable();
    const std::vector<std::string> first = TownStall_Stock(42, "north", table);
    const std::vector<std::string> second = TownStall_Stock(42, "north", table);
    EXPECT_EQ(first, second);
    EXPECT_FALSE(first.empty());
    for (const std::string& item : first) {
        const TradeGoodsEntry* entry = table.Find(item);
        ASSERT_NE(entry, nullptr) << item;
        EXPECT_EQ(entry->tier, 1) << item;
        EXPECT_EQ(TownStall_SellUnitPrice(42, "north", table, item),
                  TownStall_SellUnitPrice(42, "north", table, item)) << item;
        EXPECT_EQ(TownStall_BuyUnitPrice(42, "north", table, item),
                  TownStall_BuyUnitPrice(42, "north", table, item)) << item;
    }
}

TEST(TownStall, VariesWithSeedOrRegion) {
    const TradeGoodsTable table = MakeTownStallTable();
    const std::vector<std::string> base = TownStall_Stock(42, "north", table);
    bool differs = false;
    for (uint64_t seed = 1; seed <= 20; ++seed) {
        if (TownStall_Stock(seed, "north", table) != base) differs = true;
    }
    const char* regions[] = {"north", "south", "east", "west", "river"};
    for (const char* region : regions) {
        if (TownStall_Stock(42, region, table) != base) differs = true;
    }
    EXPECT_TRUE(differs);
}

TEST(TownStall, BuyIsHalfOfSell) {
    const TradeGoodsTable table = MakeTownStallTable();
    const std::vector<std::string> stock = TownStall_Stock(42, "north", table);
    for (const std::string& item : stock) {
        const TradeGoodsEntry* entry = table.Find(item);
        ASSERT_NE(entry, nullptr) << item;
        const int64_t sell = TownStall_SellUnitPrice(42, "north", table, item);
        EXPECT_EQ(sell, entry->buyCopper) << item;
        EXPECT_EQ(TownStall_BuyUnitPrice(42, "north", table, item), sell / 2) << item;
    }
    for (const TradeGoodsEntry& entry : table.goods) {
        bool stocked = false;
        for (const std::string& item : stock) stocked = stocked || item == entry.item;
        if (!stocked) {
            EXPECT_EQ(TownStall_SellUnitPrice(42, "north", table, entry.item), 0) << entry.item;
            EXPECT_EQ(TownStall_BuyUnitPrice(42, "north", table, entry.item), 0) << entry.item;
        }
    }
    EXPECT_EQ(TownStall_SellUnitPrice(42, "north", table, "unknown_item"), 0);
    EXPECT_EQ(TownStall_BuyUnitPrice(42, "north", table, "unknown_item"), 0);
}

TEST(TownStall, EmptyTable) {
    const TradeGoodsTable table;
    EXPECT_TRUE(TownStall_Stock(42, "north", table).empty());
    EXPECT_EQ(TownStall_SellUnitPrice(42, "north", table, "item_0"), 0);
    EXPECT_EQ(TownStall_BuyUnitPrice(42, "north", table, "item_0"), 0);
}
#endif // RAYLIBGAME_UNIT_TESTS

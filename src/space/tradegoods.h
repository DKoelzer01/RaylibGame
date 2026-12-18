#pragma once
#include <cstdint>
#include <map>
#include <string>
#include <vector>
// Trader v0 part 1 (#3781): pure goods-table logic for the stand-in trader. No GL, no world, no LLM.
// Money is int64 copper. Side "sell" charges buyCopper per unit (player buys); side "buy" pays
// TradeGoods_SellCopper per unit (player sells).
struct TradeGoodsEntry {
    std::string item;         // id as in resources/data/items.txt
    int tier = 1;             // 1..3
    int64_t buyCopper = 0;    // flat price per unit, 1..99999
    int64_t stock = 0;        // units carried, 5..20
};
struct TradeGoodsTable {
    std::vector<TradeGoodsEntry> goods;   // unique item ids, file order
    int64_t completedTrades = 0;          // successful TradeGoods_Apply count
    const TradeGoodsEntry* Find(const std::string& item) const {
        for (const TradeGoodsEntry& e : goods) if (e.item == item) return &e;
        return nullptr;
    }
};
// Parses a goods file; short reason in *err on any violation.
bool TradeGoods_LoadTable(const std::string& path, TradeGoodsTable* out, std::string* err);
// Copper paid per unit when the player sells the entry: buyCopper / 2 (integer).
int64_t TradeGoods_SellCopper(const TradeGoodsEntry& entry);
struct TradeGoodsResult {
    bool ok = false;
    std::string reason;        // rejection reason when !ok
    int64_t copperDelta = 0;   // signed player-copper change when ok (negative: player paid)
    int64_t qty = 0;
};
// Applies a direct deal; DEFINED BY A LATER CHUNK of this batch. Not defined here.
TradeGoodsResult TradeGoods_Apply(TradeGoodsTable& table, int64_t* playerCopper,
                                  std::map<std::string, int64_t>* playerItems,
                                  const std::string& side, const std::string& item, int64_t qty);

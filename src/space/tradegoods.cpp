#include "tradegoods.h"
#include <fstream>
#include <sstream>

bool TradeGoods_LoadTable(const std::string& path, TradeGoodsTable* out, std::string* err) {
    std::ifstream f(path);
    if (!f) { if (err) *err = "cannot open"; return false; }
    TradeGoodsTable table;
    int openTier = 0;                      // 0 until the first "tier" line: no goods yet
    bool seenTier[4] = { false, false, false, false };
    std::string line;
    while (std::getline(f, line)) {
        std::istringstream ls(line);
        std::string first;
        if (!(ls >> first)) continue; // blank line
        if (first[0] == '#') continue; // comment
        if (first == "tier") {
            std::string tierS;
            if (!(ls >> tierS)) { if (err) *err = "bad goods line"; return false; }
            std::string extra;
            if (ls >> extra) { if (err) *err = "extra token"; return false; }
            int64_t tier = 0;
            try { tier = std::stoll(tierS); } catch (...) { if (err) *err = "bad tier"; return false; }
            if (tier < 1 || tier > 3) { if (err) *err = "bad tier"; return false; }
            if (seenTier[tier]) { if (err) *err = "duplicate tier"; return false; }
            openTier = (int)tier;
            seenTier[tier] = true;
        } else if (first == "goods") {
            std::string id, buyS, stockS;
            if (!(ls >> id >> buyS >> stockS)) { if (err) *err = "bad goods line"; return false; }
            std::string extra;
            if (ls >> extra) { if (err) *err = "extra token"; return false; }
            if (openTier == 0) { if (err) *err = "goods before tier"; return false; }
            int64_t buy = 0, stock = 0;
            try { buy = std::stoll(buyS); } catch (...) { if (err) *err = "bad price"; return false; }
            try { stock = std::stoll(stockS); } catch (...) { if (err) *err = "bad stock"; return false; }
            if (buy < 1 || buy > 99999) { if (err) *err = "price out of range"; return false; }
            if (stock < 5 || stock > 20) { if (err) *err = "stock out of range"; return false; }
            if (table.Find(id)) { if (err) *err = "duplicate item"; return false; }
            table.goods.push_back({ id, openTier, buy, stock });
        } else {
            if (err) *err = "unknown line";
            return false;
        }
    }
    if (table.goods.empty()) { if (err) *err = "no goods"; return false; }
    *out = table;
    return true;
}

// Copper paid per unit when the player sells the entry: buyCopper / 2 (integer).
int64_t TradeGoods_SellCopper(const TradeGoodsEntry& entry) { return entry.buyCopper / 2; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include <fstream>

TEST(TradeGoods, ParseMissingFile) {
    TradeGoodsTable table;
    std::string err;
    EXPECT_FALSE(TradeGoods_LoadTable("resources/data/no_such_tradegoods.txt", &table, &err));
    EXPECT_FALSE(err.empty());
}
#endif

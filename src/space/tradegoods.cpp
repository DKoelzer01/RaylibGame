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

TEST(TradeGoods, ParseShippedTable) {
    TradeGoodsTable table;
    std::string err;
    ASSERT_TRUE(TradeGoods_LoadTable("resources/data/tradegoods.txt", &table, &err)) << err;
    ASSERT_EQ(table.goods.size(), 17u);
    const TradeGoodsEntry* stone = table.Find("stone");
    ASSERT_NE(stone, nullptr);
    EXPECT_EQ(stone->tier, 1);
    EXPECT_EQ(stone->buyCopper, 4);
    EXPECT_EQ(stone->stock, 20);
    const TradeGoodsEntry* egg = table.Find("egg");
    ASSERT_NE(egg, nullptr);
    EXPECT_EQ(egg->tier, 1);
    EXPECT_EQ(egg->buyCopper, 12);
    EXPECT_EQ(egg->stock, 16);
    const TradeGoodsEntry* ironPlate = table.Find("iron_plate");
    ASSERT_NE(ironPlate, nullptr);
    EXPECT_EQ(ironPlate->tier, 2);
    EXPECT_EQ(ironPlate->buyCopper, 40);
    EXPECT_EQ(ironPlate->stock, 10);
    const TradeGoodsEntry* advanced = table.Find("advanced_circuit");
    ASSERT_NE(advanced, nullptr);
    EXPECT_EQ(advanced->tier, 3);
    EXPECT_EQ(advanced->buyCopper, 240);
    EXPECT_EQ(advanced->stock, 5);
    EXPECT_EQ(table.Find("shears"), nullptr);
    EXPECT_EQ(TradeGoods_SellCopper(*egg), 6);
}

TEST(TradeGoods, ParseBadLines) {
    const std::string cases[] = {
        "tier 4\ngoods stone 4 20\n",
        "tier 1\ntier 1\ngoods stone 4 20\n",
        "goods stone 4 20\n",
        "tier 1\ngoods stone 4\n",
        "tier 1\ngoods stone abc 20\n",
        "tier 1\ngoods stone 4 3\n",
        "tier 1\ngoods stone 100000 20\n",
        "tier 1\ngoods stone 4 20 extra\n",
        "tier 1\ngoods stone 4 20\ngoods stone 5 10\n",
        "tier 1 extra\n",
        "tier 1\ngoods stone 4 20\nstone 4 20\n",
        "# only a comment\n\n",
    };
    for (const std::string& text : cases) {
        SCOPED_TRACE(text);
        const std::string path = UnitTest::ScratchDir() + "/bad.txt";
        { std::ofstream f(path); f << text; }
        TradeGoodsTable table;
        std::string err;
        EXPECT_FALSE(TradeGoods_LoadTable(path, &table, &err)) << text;
        EXPECT_FALSE(err.empty());
    }
    // The duplicate-tier case must fail with exactly this reason.
    const std::string dupPath = UnitTest::ScratchDir() + "/dup.txt";
    { std::ofstream f(dupPath); f << "tier 1\ntier 1\ngoods stone 4 20\n"; }
    TradeGoodsTable table;
    std::string err;
    ASSERT_FALSE(TradeGoods_LoadTable(dupPath, &table, &err));
    EXPECT_EQ(err, "duplicate tier");
}
#endif

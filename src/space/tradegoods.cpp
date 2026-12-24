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

TradeGoodsResult TradeGoods_Apply(TradeGoodsTable& table, int64_t* playerCopper,
                                  std::map<std::string, int64_t>* playerItems,
                                  const std::string& side, const std::string& item, int64_t qty) {
    TradeGoodsResult result;
    TradeGoodsEntry* entry = const_cast<TradeGoodsEntry*>(table.Find(item));
    if (!entry) { result.reason = "unknown item"; return result; }
    if (side != "sell" && side != "buy") { result.reason = "bad side"; return result; }
    if (qty < 1) { result.reason = "bad quantity"; return result; }

    if (side == "sell") {
        int64_t total = entry->buyCopper * qty;
        if (playerCopper && *playerCopper < total) { result.reason = "not enough copper"; return result; }
        if (entry->stock < qty) { result.reason = "not enough stock"; return result; }

        if (playerCopper) *playerCopper -= total;
        if (playerItems) (*playerItems)[item] += qty;
        entry->stock -= qty;
        result.copperDelta = -total;
    } else {
        if (playerItems) {
            auto it = playerItems->find(item);
            if (it == playerItems->end() || it->second < qty) { result.reason = "not enough items"; return result; }
        }

        int64_t unit = TradeGoods_SellCopper(*entry);
        if (playerCopper) *playerCopper += unit * qty;
        if (playerItems) {
            auto it = playerItems->find(item);
            it->second -= qty;
            if (it->second == 0) playerItems->erase(it);
        }
        if (entry->stock + qty > 99999) entry->stock = 99999;
        else entry->stock += qty;
        result.copperDelta = unit * qty;
    }

    table.completedTrades += 1;
    result.ok = true;
    result.qty = qty;
    return result;
}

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
    EXPECT_EQ(egg->buyCopper, 120);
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
    EXPECT_EQ(TradeGoods_SellCopper(*egg), 60);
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

TEST(TradeGoods, ApplySellBuysFromTrader) {
    TradeGoodsTable table;
    table.goods.push_back({ "stone", 1, 4, 10 });   // buyCopper 4, stock 10
    int64_t copper = 100;
    std::map<std::string, int64_t> items;
    TradeGoodsResult r = TradeGoods_Apply(table, &copper, &items, "sell", "stone", 3);
    ASSERT_TRUE(r.ok) << r.reason;
    EXPECT_EQ(r.copperDelta, -12);       // 4 * 3, the player paid
    EXPECT_EQ(r.qty, 3);
    EXPECT_EQ(copper, 88);
    EXPECT_EQ(items["stone"], 3);
    EXPECT_EQ(table.goods[0].stock, 7);
    EXPECT_EQ(table.completedTrades, 1);
}

TEST(TradeGoods, ApplyBuyPaysHalf) {
    TradeGoodsTable table;
    table.goods.push_back({ "egg", 1, 12, 5 });       // sell price 12 / 2 = 6
    table.goods.push_back({ "rope", 3, 16, 99997 });  // stock-cap case
    int64_t copper = 0;
    std::map<std::string, int64_t> items;
    items["egg"] = 10;
    items["rope"] = 5;
    TradeGoodsResult r1 = TradeGoods_Apply(table, &copper, &items, "buy", "egg", 4);
    ASSERT_TRUE(r1.ok) << r1.reason;
    EXPECT_EQ(r1.copperDelta, 24);          // 6 * 4
    EXPECT_EQ(copper, 24);
    EXPECT_EQ(items["egg"], 6);
    EXPECT_EQ(table.goods[0].stock, 9);
    TradeGoodsResult r2 = TradeGoods_Apply(table, &copper, &items, "buy", "egg", 6);
    ASSERT_TRUE(r2.ok) << r2.reason;
    EXPECT_EQ(copper, 60);
    EXPECT_EQ(items.count("egg"), 0u);       // erased at zero
    TradeGoodsResult r3 = TradeGoods_Apply(table, &copper, &items, "buy", "rope", 5);
    ASSERT_TRUE(r3.ok) << r3.reason;
    EXPECT_EQ(r3.copperDelta, 40);          // 8 * 5
    EXPECT_EQ(table.goods[1].stock, 99999); // capped, not 100002
}

TEST(TradeGoods, ApplyRejectsChangeNothing) {
    struct Case { const char* side; const char* item; int64_t qty; int64_t copper; const char* reason; };
    const Case cases[] = {
        { "sell", "dirt", 1, 100, "unknown item" },      // dirt is not in the table
        { "give", "stone", 1, 100, "bad side" },
        { "sell", "stone", 0, 100, "bad quantity" },
        { "sell", "stone", -2, 100, "bad quantity" },
        { "sell", "stone", 3, 10, "not enough copper" }, // 12 > 10 copper; stock short too: copper checked first
        { "sell", "stone", 3, 20, "not enough stock" },  // copper enough, stock 2 < 3
        { "buy", "stone", 1, 0, "not enough items" },    // the player holds glass only
    };
    for (const Case& c : cases) {
        SCOPED_TRACE(c.reason);
        TradeGoodsTable table;
        table.goods.push_back({ "stone", 1, 4, 2 });
        int64_t copper = c.copper;
        std::map<std::string, int64_t> items;
        items["glass"] = 1;
        TradeGoodsResult r = TradeGoods_Apply(table, &copper, &items, c.side, c.item, c.qty);
        EXPECT_FALSE(r.ok);
        EXPECT_EQ(r.reason, c.reason);
        EXPECT_EQ(r.copperDelta, 0);
        EXPECT_EQ(r.qty, 0);
        EXPECT_EQ(copper, c.copper);          // nothing mutated
        EXPECT_EQ(table.goods[0].stock, 2);
        EXPECT_EQ(table.completedTrades, 0);
        EXPECT_EQ(items.size(), 1u);
        EXPECT_EQ(items["glass"], 1);
        EXPECT_EQ(items.count("stone"), 0u);
    }
}

TEST(TradeGoods, ApplyCounterCounts) {
    TradeGoodsTable table;
    table.goods.push_back({ "stone", 1, 4, 20 });
    int64_t copper = 50;
    std::map<std::string, int64_t> items;
    EXPECT_EQ(table.completedTrades, 0);
    for (int i = 0; i < 3; ++i) {
        TradeGoodsResult r = TradeGoods_Apply(table, &copper, &items, "sell", "stone", 2);
        ASSERT_TRUE(r.ok) << r.reason;
    }
    EXPECT_EQ(table.completedTrades, 3);
    TradeGoodsResult bad = TradeGoods_Apply(table, &copper, &items, "sell", "stone", 20);
    EXPECT_FALSE(bad.ok);                     // 80 > 38 copper
    EXPECT_EQ(table.completedTrades, 3);      // a rejection does not count
}
#endif

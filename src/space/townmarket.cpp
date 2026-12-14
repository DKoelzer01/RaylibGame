#include "townmarket.h"
#include "inventory.h"
#include <fstream>
#include <sstream>

const TownMarketPrice* TownMarketRegion::Find(const std::string& item) const {
    for (const TownMarketPrice& p : prices) if (p.item == item) return &p;
    return nullptr;
}

const TownMarketRegion* TownMarket::FindRegion(const std::string& biome) const {
    for (const TownMarketRegion& r : regions) if (r.biome == biome) return &r;
    return nullptr;
}

bool TownMarket_Load(const std::string& path, TownMarket* out, std::string* err) {
    std::ifstream f(path);
    if (!f) { if (err) *err = "cannot open"; return false; }
    TownMarket m;
    TownMarketRegion* region = nullptr; // the `region` line currently open; items belong to it
    // A region must list what it trades: two `region` lines back to back (#3818's BadLines case) means an empty
    // region was left open, which is a broken table rather than a market with nothing to sell.
    bool openEmpty = false;
    std::string line;
    while (std::getline(f, line)) {
        std::istringstream ls(line);
        std::string first;
        if (!(ls >> first)) continue; // blank line
        if (first[0] == '#') continue; // comment
        if (first == "region") {
            std::string biome;
            if (!(ls >> biome)) { if (err) *err = "missing biome"; return false; }
            std::string extra;
            if (ls >> extra) { if (err) *err = "extra token"; return false; }
            if (m.FindRegion(biome)) { if (err) *err = "duplicate region"; return false; }
            if (openEmpty) { if (err) *err = "region without items"; return false; }
            m.regions.push_back({ biome, {} });
            region = &m.regions.back();
            openEmpty = true;
        } else if (first == "item") {
            std::string id, priceS;
            if (!region) { if (err) *err = "item before region"; return false; }
            if (!(ls >> id >> priceS)) { if (err) *err = "bad item line"; return false; }
            std::string extra;
            if (ls >> extra) { if (err) *err = "extra token"; return false; }
            int64_t price = 0;
            try { price = std::stoll(priceS); } catch (...) { if (err) *err = "bad price"; return false; }
            if (price < 1 || price > 99999) { if (err) *err = "price out of range"; return false; }
            if (region->Find(id)) { if (err) *err = "duplicate item"; return false; }
            region->prices.push_back({ id, price });
            openEmpty = false;
        } else {
            if (err) *err = "unknown line";
            return false;
        }
    }
    if (openEmpty) { if (err) *err = "region without items"; return false; } // a region left with nothing to trade
    *out = m;
    return true;
}

int64_t TownMarket_SellUnitPrice(const TownMarket& m, const std::string& biome, const std::string& item) {
    const TownMarketRegion* region = m.FindRegion(biome);
    if (!region) return 0; // no market here
    const TownMarketPrice* p = region->Find(item);
    if (!p) return 0; // not traded
    const int64_t half = p->baseCopper / 2; // the stall buys at half the base, never for free: a cheap item still pays a copper
    return half < 1 ? 1 : half;
}

int64_t TownMarket_BuyUnitPrice(const TownMarket& m, const std::string& biome, const std::string& item) {
    const TownMarketRegion* region = m.FindRegion(biome);
    if (!region) return 0;
    const TownMarketPrice* p = region->Find(item);
    return p ? p->baseCopper : 0;
}

TownMarketResult TownMarket_SellItem(const TownMarket& m, const std::string& biome, Inventory& inv, int64_t& copper,
                                     const std::string& item, int qty) {
    TownMarketResult r;
    if (qty < 1) { r.reason = "bad qty"; return r; }
    const TownMarketRegion* region = m.FindRegion(biome);
    if (!region) { r.reason = "no market here"; return r; }
    const TownMarketPrice* price = region->Find(item);
    if (!price) { r.reason = "item not traded"; return r; }
    if (inv.count(item) < qty) { r.reason = "not enough items"; return r; } // (#1446) plain units only
    // Everything checked: only now does anything move.
    const int64_t unit = TownMarket_SellUnitPrice(m, biome, item);
    inv.remove(item, qty);
    copper += unit * qty;
    r.ok = true; r.unitPrice = unit; r.total = unit * qty; r.qty = qty;
    return r;
}

TownMarketResult TownMarket_BuyItem(const TownMarket& m, const std::string& biome, Inventory& inv, int64_t& copper,
                                    const std::string& item, int qty) {
    TownMarketResult r;
    if (qty < 1) { r.reason = "bad qty"; return r; }
    const TownMarketRegion* region = m.FindRegion(biome);
    if (!region) { r.reason = "no market here"; return r; }
    const TownMarketPrice* price = region->Find(item);
    if (!price) { r.reason = "item not traded"; return r; }
    const int64_t total = TownMarket_BuyUnitPrice(m, biome, item) * qty;
    if (copper < total) { r.reason = "not enough copper"; return r; }
    // Everything checked: only now does anything move.
    copper -= total;
    inv.add(item, qty);
    r.ok = true; r.unitPrice = total / qty; r.total = total; r.qty = qty;
    return r;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include <fstream>

TEST(TownMarket, LoadsDataFile) {
    UnitTest::EnsureItemDB();
    TownMarket m;
    std::string err;
    ASSERT_TRUE(TownMarket_Load("resources/data/townmarket.txt", &m, &err)) << err;
    EXPECT_TRUE(err.empty());
    ASSERT_EQ(m.regions.size(), 3u);
    const TownMarketRegion* forest = m.FindRegion("forest");
    ASSERT_NE(forest, nullptr);
    const TownMarketPrice* coal = forest->Find("coal");
    ASSERT_NE(coal, nullptr);
    EXPECT_EQ(coal->baseCopper, 8);
    EXPECT_EQ(TownMarket_BuyUnitPrice(m, "forest", "coal"), 8);
    EXPECT_EQ(TownMarket_SellUnitPrice(m, "forest", "coal"), 4);
    EXPECT_EQ(TownMarket_SellUnitPrice(m, "forest", "egg"), 0);
    EXPECT_EQ(TownMarket_BuyUnitPrice(m, "ocean", "coal"), 0);
}

TEST(TownMarket, MissingFile) {
    UnitTest::EnsureItemDB();
    TownMarket m;
    std::string err;
    EXPECT_FALSE(TownMarket_Load("resources/data/no_such_townmarket.txt", &m, &err));
    EXPECT_FALSE(err.empty());
}

TEST(TownMarket, BadLines) {
    UnitTest::EnsureItemDB();
    const std::string cases[] = {
        "item coal 8\n",
        "region forest\nitem coal abc\n",
        "region forest\nitem coal 0\n",
        "region forest\nitem coal 100000\n",
        "region forest\nregion desert\n",
        "region forest\nitem coal 5 6\n",
        "bogus forest\n",
    };
    for (const std::string& text : cases) {
        SCOPED_TRACE(text);
        const std::string path = UnitTest::ScratchDir() + "/bad.txt";
        { std::ofstream f(path); f << text; }
        TownMarket m;
        std::string err;
        EXPECT_FALSE(TownMarket_Load(path, &m, &err)) << text;
        EXPECT_FALSE(err.empty());
    }
}

TEST(TownMarket, MinOne) {
    UnitTest::EnsureItemDB();
    const std::string path = UnitTest::ScratchDir() + "/cheap.txt";
    { std::ofstream f(path); f << "region forest\nitem coal 1\n"; }
    TownMarket m;
    std::string err;
    ASSERT_TRUE(TownMarket_Load(path, &m, &err)) << err;
    EXPECT_EQ(TownMarket_SellUnitPrice(m, "forest", "coal"), 1);
}

TEST(TownMarket, SellPaysHalf) {
    UnitTest::EnsureItemDB();
    TownMarket m;
    std::string err;
    ASSERT_TRUE(TownMarket_Load("resources/data/townmarket.txt", &m, &err)) << err;
    Inventory inv;
    inv.add("coal", 10); // ten in the bag: three pay 12 copper, eight is too many
    int64_t copper = 0;
    const TownMarketResult sold = TownMarket_SellItem(m, "forest", inv, copper, "coal", 3);
    ASSERT_TRUE(sold.ok) << sold.reason;
    EXPECT_EQ(copper, 12);
    EXPECT_EQ(inv.count("coal"), 7);
    const TownMarketResult tooMany = TownMarket_SellItem(m, "forest", inv, copper, "coal", 8);
    EXPECT_FALSE(tooMany.ok);
    EXPECT_EQ(tooMany.reason, "not enough items");
    EXPECT_EQ(copper, 12) << "a rejected trade pays nothing";
    EXPECT_EQ(inv.count("coal"), 7) << "a rejected trade takes nothing";
}

TEST(TownMarket, BuyChargesBase) {
    UnitTest::EnsureItemDB();
    TownMarket m;
    std::string err;
    ASSERT_TRUE(TownMarket_Load("resources/data/townmarket.txt", &m, &err)) << err;
    Inventory inv;
    int64_t copper = 100;
    const TownMarketResult bought = TownMarket_BuyItem(m, "forest", inv, copper, "glass", 2);
    ASSERT_TRUE(bought.ok) << bought.reason;
    EXPECT_EQ(copper, 40);
    EXPECT_EQ(inv.count("glass"), 2);
    const TownMarketResult poor = TownMarket_BuyItem(m, "forest", inv, copper, "glass", 2);
    EXPECT_FALSE(poor.ok);
    EXPECT_EQ(poor.reason, "not enough copper");
    EXPECT_EQ(copper, 40) << "two glass at the forest base of 30 copper";
    EXPECT_EQ(inv.count("glass"), 2);
    copper = 59; // a purse that cannot cover a second pair
    const TownMarketResult egg = TownMarket_BuyItem(m, "forest", inv, copper, "egg", 1);
    EXPECT_FALSE(egg.ok);
    EXPECT_EQ(egg.reason, "item not traded");
    EXPECT_EQ(copper, 59) << "an item the stall does not trade leaves the purse alone";
    EXPECT_EQ(inv.count("glass"), 2);
}
#endif

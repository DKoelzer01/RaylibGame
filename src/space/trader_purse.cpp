#include "trader_purse.h"
#include <algorithm>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <raylib.h>

namespace {
std::map<std::string, TradePurse> gPurses;

const std::map<std::string, int64_t>& Sizes() {
    static const std::map<std::string, int64_t> sizes = [] {
        std::map<std::string, int64_t> m;
        std::ifstream f("resources/data/trader_purse.txt");
        std::string line;
        while (std::getline(f, line)) {
            std::istringstream ls(line);
            std::string first, id;
            int64_t max = 0;
            if (ls >> first && first == "trader" && ls >> id >> max && max > 0) m[id] = max;
        }
        if (m.empty()) TraceLog(LOG_WARNING, "TRADER: no purse sizes read: traders buy nothing");
        return m;
    }();
    return sizes;
}

int64_t MaxOf(const std::string& id) {
    const auto it = Sizes().find(id);
    return it == Sizes().end() ? 0 : it->second;
}
} // namespace

void TradePurse_Refill(TradePurse& p, long long day) {
    if (day <= p.day) return;
    if (day - p.day >= 7) p.left = p.max;
    else p.left = std::min<int64_t>(p.max, p.left + (day * p.max / 7 - p.day * p.max / 7));
    p.day = day;
}

TradePurse& TradePurse_Get(const std::string& id, long long day) {
    const auto [it, fresh] = gPurses.try_emplace(id);
    TradePurse& p = it->second;
    if (fresh) p = { MaxOf(id), MaxOf(id), day };
    TradePurse_Refill(p, day);
    return p;
}

void TradePurse_Reset() { gPurses.clear(); }

void TradePurse_Save(FILE* f) {
    for (const auto& [id, p] : gPurses) fprintf(f, "purse %s %lld %lld\n", id.c_str(), (long long)p.left, p.day);
}

bool TradePurse_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "purse") != 0) return false;
    char line[256] = {}, id[64] = {};
    long long left = 0, day = 0;
    if (!fgets(line, sizeof line, f) || sscanf(line, " %63s %lld %lld", id, &left, &day) != 3) return true;
    const int64_t max = MaxOf(id);
    gPurses[id] = { std::clamp<int64_t>(left, 0, max), max, day };
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "tradegoods.h"
#include "trader.h"
#include "unit_helpers.h"
#include "world.h"

TEST(TradePurse, SevenDaysRefillExactlyInStepsOrAtOnce) {
    for (const int64_t max : { 400, 1500 })
        for (const long long start : { 0LL, 1LL, 3LL, 6LL, 1000LL }) {
            TradePurse steps{ 0, max, start }, jump{ 0, max, start };
            for (long long d = start + 1; d <= start + 6; ++d) TradePurse_Refill(steps, d);
            EXPECT_LT(steps.left, max);
            TradePurse_Refill(steps, start + 7);
            TradePurse_Refill(jump, start + 7);
            EXPECT_EQ(steps.left, max) << max << " from " << start;
            EXPECT_EQ(jump.left, max) << max << " from " << start;
            TradePurse_Refill(jump, start + 1000); // a long time away does not overfill
            EXPECT_EQ(jump.left, max);
            TradePurse back{ 5, max, start };
            TradePurse_Refill(back, start - 3); // an earlier day adds nothing
            EXPECT_EQ(back.left, 5);
        }
}

TEST(TradePurse, WorldClockRefillsOverAWeek) {
    TradePurse_Reset();
    const double before = WorldTime();
    SetWorldTime(0.0);
    TradePurse_Get("Otto", TradeRel_Day(WorldTime())).left = 0; // day 0, emptied
    SetWorldTime(1200.0); // one trade day (1200 s) later
    EXPECT_EQ(TradePurse_Get("Otto", TradeRel_Day(WorldTime())).left, 1500 / 7);
    SetWorldTime(7 * 1200.0); // a week later
    EXPECT_EQ(TradePurse_Get("Otto", TradeRel_Day(WorldTime())).left, 1500);
    SetWorldTime(before);
    TradePurse_Reset();
}

TEST(TradePurse, SaveAndLoadDoNotRefill) {
    TradePurse_Reset();
    TradePurse_Get("Otto", 3).left = 17;
    const std::string path = UnitTest::ScratchDir() + "/purse.txt";
    FILE* f = fopen(path.c_str(), "w");
    ASSERT_NE(f, nullptr);
    TradePurse_Save(f);
    fclose(f);
    TradePurse_Reset();
    f = fopen(path.c_str(), "r");
    ASSERT_NE(f, nullptr);
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(TradePurse_LoadLine(tok, f)) << tok;
    fclose(f);
    EXPECT_EQ(TradePurse_Get("Otto", 3).left, 17);
    EXPECT_EQ(TradePurse_Get("nobody", 3).left, 0);
    TradePurse_Reset();
}

// Two sales against one purse, one after the other as the host handles them: the second gets only what is left.
TEST(TradePurse, TheSecondSellerGetsOnlyWhatIsLeft) {
    TraderRecord rec{ "Otto", { { "egg", 12, 32 } } };
    TradePurse purse{ 40, 400, 0 };
    std::map<std::string, int64_t> a{ { "egg", 4 } }, b{ { "egg", 4 } };
    int64_t copperA = 0, copperB = 0;
    const std::string deal = "offer warm\nFine.\nbuy egg 4 8\n";
    const TraderTradeResult first = Trader_ApplyTrade(rec, &copperA, &a, deal, TradeRel_Outer(), &purse);
    const TraderTradeResult second = Trader_ApplyTrade(rec, &copperB, &b, deal, TradeRel_Outer(), &purse);
    EXPECT_EQ(first.qty, 4);
    EXPECT_EQ(second.qty, 1);
    EXPECT_EQ(copperA + copperB, 40 - purse.left);
    EXPECT_EQ(b["egg"], 3);
    const TraderTradeResult third = Trader_ApplyTrade(rec, &copperB, &b, "offer warm\nFine.\nbuy egg 3 8\n", TradeRel_Outer(), &purse); // the 3 b still has
    EXPECT_FALSE(third.ok);
    EXPECT_EQ(third.reason, "trader has only 0 copper left");
    EXPECT_EQ(b["egg"], 3);
}

// A player's payment goes into the purse, up to the maximum.
TEST(TradePurse, PaymentsFillOnlyToTheMaximum) {
    TraderRecord rec{ "Otto", { { "egg", 12, 32 } } };
    TradePurse purse{ 390, 400, 0 };
    std::map<std::string, int64_t> items;
    int64_t copper = 100;
    ASSERT_TRUE(Trader_ApplyTrade(rec, &copper, &items, "offer warm\nFine.\nsell egg 2 15\n", TradeRel_Outer(), &purse).ok);
    EXPECT_EQ(copper, 70);
    EXPECT_EQ(purse.left, 400);
}

// (Planner 7471) No loop between the stand-in trader and the caravan may gain copper, at any relationship tier.
TEST(TradePurse, NoBuyAndSellLoopBetweenTradersGainsCopper) {
    TraderRecord otto;
    TradeGoodsTable caravan;
    std::vector<TradeRelTier> tiers;
    std::string err;
    ASSERT_TRUE(Trader_LoadStock("resources/data/trader_stock.txt", &otto, &err)) << err;
    ASSERT_TRUE(TradeGoods_LoadTable("resources/data/tradegoods.txt", &caravan, &err)) << err;
    ASSERT_TRUE(TradeRel_LoadTable("resources/data/trader_relationship.txt", &tiers, &err)) << err;
    for (const TraderStockEntry& e : otto.stock) {
        const TradeGoodsEntry* c = caravan.Find(e.item);
        if (!c) continue;
        for (const TradeRelTier& t : tiers) {
            EXPECT_LE(TradeRel_ReceiveCopper(e.priceCopper, t.receiveBestPct), c->buyCopper) << e.item << " " << t.name;
            EXPECT_LE(TradeGoods_SellCopper(*c), TradeRel_PayCopper(e.priceCopper, t.payBestPct)) << e.item << " " << t.name;
        }
    }
}

// The stock goes with the world: saved, read back, and the file's again in a world without the lines.
TEST(TradePurse, TraderStockSavesAndResets) {
    Trader_StockReset();
    TraderRecord* t = Trader_Stock();
    ASSERT_NE(t, nullptr);
    const int64_t full = t->Find("egg")->stock;
    for (TraderStockEntry& e : t->stock) if (e.item == "egg") e.stock = 0;
    const std::string path = UnitTest::ScratchDir() + "/tstock.txt";
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_NE(f, nullptr);
    Trader_StockSave(f);
    Trader_StockReset();
    EXPECT_EQ(Trader_Stock()->Find("egg")->stock, full);
    rewind(f);
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(Trader_StockLoadLine(tok, f)) << tok;
    fclose(f);
    EXPECT_EQ(Trader_Stock()->Find("egg")->stock, 0);
    Trader_StockReset();
}
#endif

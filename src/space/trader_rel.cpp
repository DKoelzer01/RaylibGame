#include "trader_rel.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <utility>
#include <raylib.h>

namespace {
constexpr int64_t kCopperPerPoint = 500; // GUESS
constexpr int kDayCap = 5;               // GUESS: points a day from trade
constexpr int kTradeStop = 40;           // GUESS: trade alone raises points no further

struct Entry {
    int points = 0;
    long long day = -1;                  // the game day `net` and `applied` belong to (-1: never traded)
    int64_t carry = 0;                   // value left over from earlier days
    int applied = 0;                     // points trade added today
    std::map<std::string, int64_t> net;  // today's net list value by item
};
std::map<std::pair<std::string, std::string>, Entry> gTable; // (player, trader)

int64_t DayValue(const Entry& e) {
    int64_t v = e.carry;
    for (const auto& kv : e.net) v += std::llabs(kv.second);
    return v;
}

const std::vector<TradeRelTier>& Tiers() {
    static const std::vector<TradeRelTier> tiers = [] {
        std::vector<TradeRelTier> t;
        std::string err;
        if (!TradeRel_LoadTable("resources/data/trader_relationship.txt", &t, &err)) {
            TraceLog(LOG_WARNING, "TRADER: relationship table: %s; worst prices for everyone", err.c_str());
            t = { { "hostile", -100, 150, 150, 50, 50 } };
        }
        return t;
    }();
    return tiers;
}
} // namespace

bool TradeRel_LoadTable(const std::string& path, std::vector<TradeRelTier>* out, std::string* err) {
    auto fail = [&](const char* why) { if (err) *err = why; return false; };
    std::ifstream f(path);
    if (!f) return fail("cannot open");
    std::vector<TradeRelTier> tiers;
    std::string line;
    while (std::getline(f, line)) {
        std::istringstream ls(line);
        std::string first, extra;
        if (!(ls >> first) || first[0] == '#') continue;
        TradeRelTier t;
        if (first != "tier" || !(ls >> t.name >> t.minPoints >> t.payOpenPct >> t.payBestPct >> t.receiveOpenPct >> t.receiveBestPct) ||
            (ls >> extra)) return fail("bad line");
        if (tiers.empty() ? t.minPoints != -100 : t.minPoints <= tiers.back().minPoints || t.minPoints > 100)
            return fail("points must rise from -100");
        if (t.payBestPct < 100 || t.payOpenPct > 150 || t.receiveOpenPct < 50 || t.receiveBestPct > 90)
            return fail("outside the outer limits");
        if (t.payOpenPct < t.payBestPct || t.receiveOpenPct > t.receiveBestPct) return fail("opening beats best");
        tiers.push_back(t);
    }
    if (tiers.empty()) return fail("no tiers");
    *out = tiers;
    return true;
}

TradeRel TradeRel_Read(const std::string& player, const std::string& trader) {
    TradeRel r;
    const auto it = gTable.find({ player, trader });
    if (it != gTable.end()) r.points = it->second.points;
    const TradeRelTier* tier = &Tiers().front();
    for (const TradeRelTier& t : Tiers())
        if (r.points >= t.minPoints) tier = &t;
    r.tier = tier->name;
    r.payOpenPct = tier->payOpenPct;
    r.payBestPct = tier->payBestPct;
    r.receiveOpenPct = tier->receiveOpenPct;
    r.receiveBestPct = tier->receiveBestPct;
    return r;
}

TradeRel TradeRel_Outer() {
    TradeRel r;
    r.payOpenPct = 150;
    r.receiveOpenPct = 50;
    return r;
}

int64_t TradeRel_PayCopper(int64_t listCopper, int pct) { return (listCopper * pct + 99) / 100; }
int64_t TradeRel_ReceiveCopper(int64_t listCopper, int pct) { return listCopper * pct / 100; }

long long TradeRel_Day(double worldSeconds) { return (long long)std::floor(worldSeconds / kTradeDaySeconds); }

void TradeRel_ReplacePlayer(const std::string& from, const std::string& to) {
    if (from == to) return;
    for (auto it = gTable.lower_bound({ from, "" }); it != gTable.end() && it->first.first == from; it = gTable.erase(it))
        gTable[{ to, it->first.second }] = it->second;
}

void TradeRel_RecordTrade(const std::string& player, const std::string& trader, const std::string& item,
                          int64_t listValue, long long day) {
    Entry& e = gTable[{ player, trader }];
    if (e.day != day) {
        if (e.day >= 0) {
            const int64_t v = DayValue(e);
            e.carry = v >= kDayCap * kCopperPerPoint ? 0 : v % kCopperPerPoint; // beyond the day's cap: dropped
        }
        e.day = day;
        e.net.clear();
        e.applied = 0;
    }
    e.net[item] += listValue;
    const int earned = (int)std::min<int64_t>(DayValue(e) / kCopperPerPoint, kDayCap);
    // A buy-back lowers `earned` and takes back what it had added.
    const int now = std::min(earned, e.applied + std::max(0, kTradeStop - e.points));
    e.points = std::clamp(e.points + now - e.applied, -100, 100);
    e.applied = now;
}

void TradeRel_Reset() { gTable.clear(); }

void TradeRel_Save(FILE* f) {
    for (const auto& [key, e] : gTable) {
        fprintf(f, "traderel %s %s %d %lld %lld %d\n", key.first.c_str(), key.second.c_str(), e.points, e.day,
                (long long)e.carry, e.applied);
        for (const auto& [item, value] : e.net)
            fprintf(f, "traderel_net %s %s %s %lld\n", key.first.c_str(), key.second.c_str(), item.c_str(), (long long)value);
    }
}

bool TradeRel_LoadLine(const char* tok, FILE* f) {
    const bool head = strcmp(tok, "traderel") == 0;
    if (!head && strcmp(tok, "traderel_net") != 0) return false;
    char line[512] = {}, player[128] = {}, trader[64] = {}, item[64] = {};
    if (!fgets(line, sizeof line, f)) return true;
    if (head) {
        int points = 0, applied = 0;
        long long day = -1, carry = 0;
        if (sscanf(line, " %127s %63s %d %lld %lld %d", player, trader, &points, &day, &carry, &applied) != 6) return true;
        Entry& e = gTable[{ player, trader }];
        e.points = std::clamp(points, -100, 100);
        e.day = day;
        e.carry = std::clamp<long long>(carry, 0, kCopperPerPoint - 1);
        e.applied = std::clamp(applied, 0, kDayCap);
    } else {
        long long value = 0;
        if (sscanf(line, " %127s %63s %63s %lld", player, trader, item, &value) != 4) return true;
        gTable[{ player, trader }].net[item] = std::clamp<long long>(value, -1000000000000LL, 1000000000000LL);
    }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(TraderRel, ShippedTableHasTheDesignTiersAndNoLoopGainsCopper) {
    std::vector<TradeRelTier> t;
    std::string err;
    ASSERT_TRUE(TradeRel_LoadTable("resources/data/trader_relationship.txt", &t, &err)) << err;
    ASSERT_EQ(t.size(), 5u);
    const int mins[] = { -100, -49, -9, 20, 60 }, pay[] = { 150, 135, 125, 112, 100 }, recv[] = { 50, 60, 70, 80, 90 };
    for (size_t i = 0; i < t.size(); ++i) {
        EXPECT_EQ(t[i].minPoints, mins[i]);
        EXPECT_EQ(t[i].payBestPct, pay[i]);
        EXPECT_EQ(t[i].receiveBestPct, recv[i]);
        for (int64_t list = 1; list <= 500; ++list) {
            EXPECT_GE(TradeRel_PayCopper(list, t[i].payBestPct), list);
            EXPECT_LE(TradeRel_ReceiveCopper(list, t[i].receiveBestPct), list);
        }
    }
}

TEST(TraderRel, TableRejectsLimitsBreaks) {
    const std::string path = UnitTest::ScratchDir() + "/trader_rel_table.txt";
    for (const char* bad : { "tier a -100 150 99 50 50\n", "tier a -100 151 150 50 50\n", "tier a -100 150 150 49 50\n",
             "tier a -100 150 150 50 91\n", "tier a -100 120 130 50 50\n", "tier a -100 150 150 70 60\n",
             "tier a -90 150 150 50 50\n", "tier a -100 150 150 50 50\ntier b -100 150 150 50 50\n", "tier a -100 150\n", "" }) {
        { std::ofstream f(path); f << bad; }
        std::vector<TradeRelTier> t;
        std::string err;
        EXPECT_FALSE(TradeRel_LoadTable(path, &t, &err)) << bad;
        EXPECT_FALSE(err.empty()) << bad;
    }
}

TEST(TraderRel, ReadPicksTheTierByPoints) {
    TradeRel_Reset();
    EXPECT_EQ(TradeRel_Read("p", "Otto").tier, "neutral");
    const std::pair<int, const char*> at[] = { { -100, "hostile" }, { -50, "hostile" }, { -49, "wary" }, { -10, "wary" },
        { -9, "neutral" }, { 19, "neutral" }, { 20, "liked" }, { 59, "liked" }, { 60, "trusted" }, { 100, "trusted" } };
    for (const auto& [points, tier] : at) {
        gTable[{ "p", "Otto" }].points = points;
        EXPECT_EQ(TradeRel_Read("p", "Otto").tier, tier) << points;
    }
    EXPECT_EQ(TradeRel_Read("q", "Otto").tier, "neutral"); // another player's own entry
    EXPECT_EQ(TradeRel_Read("p", "Bo").tier, "neutral");
    TradeRel_Reset();
}

TEST(TraderRel, TradeGainsCarryCapsAndBuyBacks) {
    TradeRel_Reset();
    const auto points = [] { return TradeRel_Read("p", "Otto").points; };
    TradeRel_RecordTrade("p", "Otto", "egg", 480, 1);
    EXPECT_EQ(points(), 0);
    TradeRel_RecordTrade("p", "Otto", "egg", 120, 1);
    EXPECT_EQ(points(), 1);
    TradeRel_RecordTrade("p", "Otto", "egg", -600, 1); // all bought back
    EXPECT_EQ(points(), 0);
    TradeRel_RecordTrade("p", "Otto", "egg", 700, 1);
    EXPECT_EQ(points(), 1);
    TradeRel_RecordTrade("p", "Otto", "shears", -300, 2); // 200 carried from day 1 + 300
    EXPECT_EQ(points(), 2);
    TradeRel_RecordTrade("p", "Otto", "egg", 100000, 3);
    EXPECT_EQ(points(), 7); // +5 a day
    TradeRel_RecordTrade("p", "Otto", "egg", 100, 4); // nothing carried past the cap
    EXPECT_EQ(points(), 7);
    for (int day = 5; day < 30; ++day) TradeRel_RecordTrade("p", "Otto", "egg", 100000, day);
    EXPECT_EQ(points(), 40);
    gTable[{ "p", "Otto" }].points = 55; // raised by something else: trade neither adds nor takes
    TradeRel_RecordTrade("p", "Otto", "egg", 100000, 30);
    EXPECT_EQ(points(), 55);
    TradeRel_Reset();
}

TEST(TraderRel, TradeDayIsWorldWide) {
    EXPECT_EQ(TradeRel_Day(0.0), 0);
    EXPECT_EQ(TradeRel_Day(1199.9), 0);
    EXPECT_EQ(TradeRel_Day(1200.0), 1);
    TradeRel_Reset();
    TradeRel_RecordTrade("p", "Otto", "egg", 100000, TradeRel_Day(10.0));
    TradeRel_RecordTrade("p", "Otto", "egg", 100000, TradeRel_Day(1100.0)); // same day: the cap holds
    EXPECT_EQ(TradeRel_Read("p", "Otto").points, 5);
    TradeRel_Reset();
}

TEST(TraderRel, ReplacePlayerMovesEveryEntry) {
    TradeRel_Reset();
    TradeRel_RecordTrade("old", "Otto", "egg", 800, 3);
    TradeRel_RecordTrade("old", "Bo", "egg", 1500, 3);
    TradeRel_RecordTrade("other", "Otto", "egg", 500, 3);
    TradeRel_ReplacePlayer("old", "new");
    EXPECT_EQ(TradeRel_Read("new", "Otto").points, 1);
    EXPECT_EQ(TradeRel_Read("new", "Bo").points, 3);
    EXPECT_EQ(TradeRel_Read("old", "Otto").points, 0);
    EXPECT_EQ(TradeRel_Read("old", "Bo").points, 0);
    EXPECT_EQ(TradeRel_Read("other", "Otto").points, 1);
    TradeRel_RecordTrade("new", "Otto", "egg", -800, 3); // the day's net moved too
    EXPECT_EQ(TradeRel_Read("new", "Otto").points, 0);
    TradeRel_Reset();
}

TEST(TraderRel, SaveRoundTripKeepsDayCounters) {
    TradeRel_Reset();
    TradeRel_RecordTrade("p", "Otto", "egg", 800, 3);
    const std::string path = UnitTest::ScratchDir() + "/trader_rel_save.txt";
    FILE* f = fopen(path.c_str(), "w");
    ASSERT_NE(f, nullptr);
    TradeRel_Save(f);
    fclose(f);
    TradeRel_Reset();
    EXPECT_EQ(TradeRel_Read("p", "Otto").points, 0);
    f = fopen(path.c_str(), "r");
    ASSERT_NE(f, nullptr);
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(TradeRel_LoadLine(tok, f)) << tok;
    EXPECT_FALSE(TradeRel_LoadLine("caravan_next", f));
    fclose(f);
    EXPECT_EQ(TradeRel_Read("p", "Otto").points, 1);
    TradeRel_RecordTrade("p", "Otto", "egg", -800, 3); // the same day's net came back with it
    EXPECT_EQ(TradeRel_Read("p", "Otto").points, 0);
    TradeRel_Reset();
}
#endif

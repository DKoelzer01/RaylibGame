#include "caravan.h"
#include "gamerng.h"
#include "inventory.h"
#include "net.h"
#include "netproto.h"
#include "player.h"
#include "plots.h"
#include "scene.h"
#include "world.h"
#include "worldtypes.h"

#include <algorithm>
#include <cstdio>
#include <cstring>

namespace {
    // The visit's window and where it stands; nextVisit < 0 until the first roll (Caravan_Update, the authority only).
    double nextVisit = -1.0, visitStart = -1.0, visitEnd = -1.0;
    uint32_t visitId = 0;
    uint64_t standBody = 0;
    DVec3 standLocal{};
    bool barterOpen = false, force = false;
    int64_t tradesDone = 0;
    uint32_t stateRev = 1, mirrorSeq = 0; // (#3781) the host's change counter; the last seq a client applied
    TradeGoodsTable goods;

    // What the caravan carries: a fresh table of the tier 1 goods (a trader that comes by foot carries the cheap stuff).
    // A table that will not load leaves the caravan empty rather than half stocked.
    void LoadStock() {
        TradeGoodsTable all;
        std::string err;
        if (!TradeGoods_LoadTable("resources/data/tradegoods.txt", &all, &err)) { goods = TradeGoodsTable(); return; }
        goods = TradeGoodsTable();
        for (const TradeGoodsEntry& e : all.goods) if (e.tier == 1) goods.goods.push_back(e);
    }

    double VisitGap() {
        return kCaravanVisitMinGapSeconds + (kCaravanVisitMaxGapSeconds - kCaravanVisitMinGapSeconds) * GameRng_Unit();
    }
}

void Caravan_Update(Scene& world, float dt) {
    (void)world; (void)dt;
    if (!Net_IsAuthority()) return;
    const double now = WorldTime();
    if (nextVisit < 0) nextVisit = now + VisitGap();
    if (visitEnd > now) return;
    if (!force && now < nextVisit) return;
    Planetoid* b = player.nearest;
    if (!b || !b->plots || b->plots->plots.empty()) return; // nowhere to stand: the timer stays due.
    visitStart = now; visitEnd = now + kCaravanVisitSeconds; ++visitId; barterOpen = false;
    standBody = b->id; standLocal = b->plots->plots.front()->origin;
    LoadStock();
    nextVisit = now + VisitGap();
    force = false; ++stateRev;
    printf("caravan: visit %u stands on %s until world time %.0f (next in %.0f min)\n", visitId, b->name.c_str(), visitEnd, (nextVisit - now) / 60.0);
}

void Caravan_Reset() {
    nextVisit = -1.0; visitStart = -1.0; visitEnd = -1.0; visitId = 0;
    standBody = 0; standLocal = DVec3{};
    barterOpen = false; force = false; tradesDone = 0; stateRev = 1; mirrorSeq = 0;
    LoadStock();
}

// The visit as the world file holds it (#3781): the window, its id, the body and body-local spot it stands on, the
// next visit's time and what it traded; one line per good it carries.
void Caravan_Save(FILE* f) {
    fprintf(f, "caravan_visit %.3f %.3f %u %llu %.3f %.3f %.3f\n", visitStart, visitEnd, visitId, (unsigned long long)standBody, standLocal.x, standLocal.y, standLocal.z);
    fprintf(f, "caravan_next %.3f\n", nextVisit);
    fprintf(f, "caravan_trades %lld\n", (long long)tradesDone);
    // The table in memory holds tier-1 defaults even between visits; only write the stock lines when a visit is active.
    if (visitEnd > WorldTime()) {
        for (const TradeGoodsEntry& e : goods.goods) fprintf(f, "caravan_good %s %lld\n", e.item.c_str(), (long long)e.stock);
    }
}
bool Caravan_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "caravan_visit") == 0) {
        double s, e, sx, sy, sz; unsigned id; unsigned long long body;
        if (fscanf(f, " %lf %lf %u %llu %lf %lf %lf", &s, &e, &id, &body, &sx, &sy, &sz) == 7) {
            visitStart = s; visitEnd = e; visitId = id; standBody = body; standLocal = DVec3(sx, sy, sz);
        }
        return true;
    }
    if (strcmp(tok, "caravan_next") == 0) {
        double t; if (fscanf(f, " %lf", &t) == 1) nextVisit = t;
        return true;
    }
    if (strcmp(tok, "caravan_trades") == 0) {
        long long n; if (fscanf(f, " %lld", &n) == 1) tradesDone = n;
        return true;
    }
    if (strcmp(tok, "caravan_good") == 0) {
        char line[128] = {};
        if (fgets(line, sizeof line, f)) {
            char item[64] = {}; long long st = 0;
            if (sscanf(line, " %63s %lld", item, &st) == 2) if (TradeGoodsEntry* ge = const_cast<TradeGoodsEntry*>(goods.Find(item))) ge->stock = std::min<long long>(st, Inventory::kMaxSavedCenti / 100); // (#3552) in units
        }
        return true;
    }
    return false;
}

bool Caravan_VisitActive() { return visitEnd > WorldTime(); }
double Caravan_VisitEnd() { return visitEnd; }
uint32_t Caravan_VisitId() { return visitId; }
double Caravan_NextVisit() { return nextVisit; }
uint64_t Caravan_StandBody() { return standBody; }
DVec3 Caravan_StandPoint() { return standLocal; }

bool Caravan_NearStand(uint64_t bodyId, DVec3 local) {
    return Caravan_VisitActive() && standBody != 0 && bodyId == standBody && (local - standLocal).length() <= kCaravanNearMeters;
}
bool Caravan_BarterAvailable() {
    return player.nearest && Caravan_NearStand(player.nearest->id, player.nearest->toLocalD(player.position));
}

bool Caravan_RequestBarter() {
    if (!Caravan_BarterAvailable()) return false;
    barterOpen = true;
    return true;
}
bool Caravan_BarterOpen() { return barterOpen && Caravan_VisitActive(); }
void Caravan_CloseBarter() { barterOpen = false; }
int64_t Caravan_TradesCompleted() { return tradesDone; }

int64_t Caravan_StockOf(const std::string& item) {
    const TradeGoodsEntry* e = goods.Find(item);
    return e ? e->stock : 0;
}
std::vector<TradeGoodsEntry> Caravan_Goods() { return goods.goods; }

TradeGoodsResult Caravan_Deal(int64_t* playerCopper, std::map<std::string, int64_t>* playerItems,
                              const std::string& side, const std::string& item, int64_t qty) {
    TradeGoodsResult r;
    if (!Caravan_VisitActive()) { r.reason = "no caravan here"; return r; }
    r = TradeGoods_Apply(goods, playerCopper, playerItems, side, item, qty);
    if (r.ok) { ++tradesDone; ++stateRev; }
    return r;
}

uint32_t Caravan_StateRev() { return stateRev; }
MsgCaravanState Caravan_StateMsg() {
    MsgCaravanState m;
    m.seq = stateRev; m.active = Caravan_VisitActive() && standBody != 0; m.visitId = visitId;
    if (!m.active) return m; // no visit: nothing else to say
    m.visitEnd = visitEnd; m.body = standBody; m.stand = standLocal;
    for (const TradeGoodsEntry& e : goods.goods) { if (m.goods.size() >= kNetCaravanGoodsMax) break; m.goods.push_back({ e.item, e.stock }); }
    return m;
}
void Caravan_ResetMirror() {
    mirrorSeq = 0; visitStart = -1.0; visitEnd = -1.0; visitId = 0; standBody = 0; standLocal = DVec3{}; barterOpen = false;
    LoadStock();
}
bool Caravan_ApplyMirror(const MsgCaravanState& m) {
    if (m.seq <= mirrorSeq) return false;
    mirrorSeq = m.seq;
    visitId = m.visitId;
    if (!m.active) { visitStart = -1.0; visitEnd = -1.0; barterOpen = false; return true; }
    // (a visit lasts kCaravanVisitSeconds: an end further off than that is clamped, so a bad host cannot pin a visit open)
    visitEnd = std::min(m.visitEnd, WorldTime() + kCaravanVisitSeconds); visitStart = visitEnd - kCaravanVisitSeconds; standBody = m.body; standLocal = m.stand;
    LoadStock(); // the prices come from our own table; the stock from the host (a good it does not name is out)
    for (TradeGoodsEntry& e : goods.goods) {
        e.stock = 0;
        for (const NetCaravanGood& g : m.goods) if (g.item == e.item) { e.stock = g.stock; break; }
    }
    return true;
}
void Caravan_ForceVisit() { force = true; }
void Caravan_SetVisitForTests(double start, double end, uint32_t id, double next) {
    visitStart = start; visitEnd = end; visitId = id; nextVisit = next;
}
void Caravan_SetStandForTests(uint64_t bodyId, DVec3 local) { standBody = bodyId; standLocal = local; }

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include <fstream>
#include <string>

TEST(Caravan, StockFromTier1Only) {
    Caravan_Reset();
    Caravan_SetVisitForTests(-10, 300, 7, 5000);
    EXPECT_TRUE(Caravan_VisitActive());
    EXPECT_EQ(Caravan_StockOf("stone"), 20);
    EXPECT_EQ(Caravan_StockOf("bitterroot"), 12);
    EXPECT_EQ(Caravan_StockOf("iron_plate"), 0);   // tier 2: not carried
    EXPECT_EQ(Caravan_StockOf("no_such"), 0);
    EXPECT_EQ(Caravan_Goods().size(), 7u);
}

TEST(Caravan, DealChangesStockAndCounter) {
    Caravan_Reset();
    Caravan_SetVisitForTests(-10, 300, 7, 5000);
    int64_t copper = 100;
    std::map<std::string, int64_t> items;
    TradeGoodsResult r = Caravan_Deal(&copper, &items, "sell", "stone", 3);
    EXPECT_TRUE(r.ok);
    EXPECT_EQ(r.copperDelta, -12);
    EXPECT_EQ(copper, 88);
    EXPECT_EQ(items["stone"], 3);
    EXPECT_EQ(Caravan_StockOf("stone"), 17);
    EXPECT_EQ(Caravan_TradesCompleted(), 1);
    EXPECT_FALSE(Caravan_Deal(&copper, &items, "sell", "stone", 100).ok); // more than it carries
    EXPECT_EQ(Caravan_TradesCompleted(), 1);
}

// (#3552) A saved stock near 2^63 is clamped, so a later buy cannot overflow it.
TEST(Caravan, SavedStockAtTheIntLimitIsClamped) {
    Caravan_Reset();
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    fputs(" stone 9223372036854775807\n", f);
    rewind(f);
    EXPECT_TRUE(Caravan_LoadLine("caravan_good", f));
    fclose(f);
    EXPECT_EQ(Caravan_StockOf("stone"), Inventory::kMaxSavedCenti / 100);
    Caravan_Reset();
}

TEST(Caravan, DealRefusedWithoutVisit) {
    Caravan_Reset();
    EXPECT_FALSE(Caravan_Deal(nullptr, nullptr, "sell", "stone", 1).ok);
    EXPECT_EQ(Caravan_TradesCompleted(), 0);
}

TEST(Caravan, VisitWindowAndTimer) {
    const double now = WorldTime();
    Caravan_SetVisitForTests(now - 5, now + 300, 3, now + 4000);
    EXPECT_TRUE(Caravan_VisitActive());
    EXPECT_EQ(Caravan_VisitEnd(), now + 300);
    EXPECT_EQ(Caravan_VisitId(), 3u);
    EXPECT_EQ(Caravan_NextVisit(), now + 4000);
    Caravan_SetVisitForTests(now - 400, now - 100, 3, now + 4000);
    EXPECT_FALSE(Caravan_VisitActive());
    EXPECT_FALSE(Caravan_BarterOpen());
}

TEST(Caravan, BarterSeam) {
    Caravan_Reset();
    Planetoid body("unit", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 60000.0f); // as cavegas.cpp:408
    Planetoid* saved = player.nearest;
    DVec3 savedPos = player.position;
    player.nearest = &body;
    player.position = DVec3{ 0, 0, 0 };
    Caravan_SetVisitForTests(WorldTime() - 5.0, WorldTime() + 300.0, 1, WorldTime() + 4000.0);
    Caravan_SetStandForTests(body.id, DVec3{ 0, 0, 0 });
    EXPECT_TRUE(Caravan_BarterAvailable());
    EXPECT_TRUE(Caravan_RequestBarter());
    EXPECT_TRUE(Caravan_BarterOpen());
    Caravan_CloseBarter();
    EXPECT_FALSE(Caravan_BarterOpen());
    player.position = DVec3{ 100.0, 0, 0 }; // out of the 12 m reach
    EXPECT_FALSE(Caravan_BarterAvailable());
    EXPECT_FALSE(Caravan_RequestBarter());
    player.position = savedPos;
    player.nearest = saved;
    Caravan_Reset();
}

TEST(Caravan, MirrorGivesAClientTheHostsVisit) { // (#3781)
    Caravan_Reset();
    Caravan_SetVisitForTests(WorldTime() - 5.0, WorldTime() + 300.0, 4, WorldTime() + 4000.0);
    Caravan_SetStandForTests(77u, DVec3{ 5.0, 6.0, 7.0 });
    int64_t copper = 100; std::map<std::string, int64_t> items;
    const uint32_t rev0 = Caravan_StateRev();
    ASSERT_TRUE(Caravan_Deal(&copper, &items, "sell", "stone", 3).ok);
    EXPECT_GT(Caravan_StateRev(), rev0);                      // a deal is a change the clients hear
    const MsgCaravanState msg = Caravan_StateMsg();
    EXPECT_TRUE(msg.active); EXPECT_EQ(msg.body, 77u); EXPECT_EQ(msg.visitId, 4u);
    Caravan_Reset();                                           // the "client": nothing yet
    EXPECT_FALSE(Caravan_VisitActive());
    EXPECT_TRUE(Caravan_ApplyMirror(msg));
    EXPECT_TRUE(Caravan_VisitActive());
    EXPECT_EQ(Caravan_VisitId(), 4u);
    EXPECT_EQ(Caravan_StandBody(), 77u);
    EXPECT_DOUBLE_EQ(Caravan_StandPoint().y, 6.0);
    EXPECT_EQ(Caravan_StockOf("stone"), 17);
    EXPECT_TRUE(Caravan_NearStand(77u, DVec3{ 5.0, 6.0, 12.0 }));
    EXPECT_FALSE(Caravan_NearStand(77u, DVec3{ 5.0, 6.0, 40.0 }));
    EXPECT_FALSE(Caravan_NearStand(78u, DVec3{ 5.0, 6.0, 7.0 }));
    EXPECT_FALSE(Caravan_ApplyMirror(msg));                    // the same seq again: nothing changes
    MsgCaravanState older = msg; older.seq = msg.seq - 1; older.goods[0].stock = 1;
    EXPECT_FALSE(Caravan_ApplyMirror(older));                  // a late older state is ignored
    EXPECT_EQ(Caravan_StockOf("stone"), 17);
    MsgCaravanState newer = msg; ++newer.seq; for (NetCaravanGood& g : newer.goods) if (g.item == "stone") g.stock = 16;
    EXPECT_TRUE(Caravan_ApplyMirror(newer));
    EXPECT_EQ(Caravan_StockOf("stone"), 16);
    MsgCaravanState gone; gone.seq = newer.seq + 1; gone.active = false;
    EXPECT_TRUE(Caravan_ApplyMirror(gone));
    EXPECT_FALSE(Caravan_VisitActive());
    EXPECT_FALSE(Caravan_NearStand(77u, DVec3{ 5.0, 6.0, 7.0 }));
    Caravan_Reset();
}

TEST(Caravan, MirrorResetLetsASecondHostWithALowerSeqIn) { // (#3781)
    Caravan_Reset();
    MsgCaravanState a; a.seq = 50; a.active = true; a.visitId = 1; a.visitEnd = WorldTime() + 100.0; a.body = 5; a.goods = { { "stone", 9 } };
    ASSERT_TRUE(Caravan_ApplyMirror(a));
    MsgCaravanState b = a; b.seq = 2; b.body = 6; b.goods = { { "stone", 3 } };
    EXPECT_FALSE(Caravan_ApplyMirror(b));            // the same host: a lower seq is stale
    Caravan_ResetMirror();                           // a disconnect or a new Welcome
    EXPECT_FALSE(Caravan_VisitActive());
    EXPECT_TRUE(Caravan_ApplyMirror(b));             // another host starts low
    EXPECT_EQ(Caravan_StandBody(), 6u); EXPECT_EQ(Caravan_StockOf("stone"), 3);
    MsgCaravanState far = b; far.seq = 3; far.visitEnd = WorldTime() + 1e9;
    EXPECT_TRUE(Caravan_ApplyMirror(far));
    EXPECT_LE(Caravan_VisitEnd(), WorldTime() + kCaravanVisitSeconds + 1.0); // clamped
    Caravan_Reset();
}

TEST(Caravan, NoVisitSendsAnInactiveState) { // (#3781)
    Caravan_Reset();
    const MsgCaravanState m = Caravan_StateMsg();
    EXPECT_FALSE(m.active); EXPECT_TRUE(m.goods.empty());
    Caravan_Reset();
}

TEST(Caravan, SaveLoadRoundTrip) {
    Caravan_Reset();
    Caravan_SetVisitForTests(-5.0, 300.0, 9, 5000.0);
    Caravan_SetStandForTests(1234u, DVec3{ 1.0, 2.0, 3.0 });
    int64_t copper = 100;
    std::map<std::string, int64_t> items;
    ASSERT_TRUE(Caravan_Deal(&copper, &items, "sell", "stone", 3).ok);
    const std::string path = UnitTest::ScratchDir() + "/caravan.sav";
    FILE* f = fopen(path.c_str(), "w");
    ASSERT_NE(f, nullptr);
    Caravan_Save(f);
    fclose(f);
    Caravan_Reset();
    EXPECT_FALSE(Caravan_VisitActive());
    f = fopen(path.c_str(), "r");
    ASSERT_NE(f, nullptr);
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) EXPECT_TRUE(Caravan_LoadLine(tok, f)) << tok;
    fclose(f);
    EXPECT_TRUE(Caravan_VisitActive());
    EXPECT_EQ(Caravan_VisitId(), 9u);
    EXPECT_DOUBLE_EQ(Caravan_VisitEnd(), 300.0);
    EXPECT_DOUBLE_EQ(Caravan_NextVisit(), 5000.0);
    EXPECT_EQ(Caravan_StandBody(), 1234u);
    EXPECT_DOUBLE_EQ(Caravan_StandPoint().x, 1.0);
    EXPECT_DOUBLE_EQ(Caravan_StandPoint().y, 2.0);
    EXPECT_DOUBLE_EQ(Caravan_StandPoint().z, 3.0);
    EXPECT_EQ(Caravan_TradesCompleted(), 1);
    EXPECT_EQ(Caravan_StockOf("stone"), 17);
    Caravan_Reset();
}

TEST(Caravan, SaveOmitsStockLinesWithoutVisit) {
    Caravan_Reset(); // tier-1 defaults in memory, visitEnd = -1: no visit
    const std::string path = UnitTest::ScratchDir() + "/caravan_novisit.sav";
    FILE* f = fopen(path.c_str(), "w");
    ASSERT_NE(f, nullptr);
    Caravan_Save(f);
    fclose(f);
    std::string a;
    {
        std::ifstream in(path);
        a.assign((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    }
    Caravan_Reset();
    f = fopen(path.c_str(), "r");
    ASSERT_NE(f, nullptr);
    char tok[64] = {};
    while (fscanf(f, " %63s", tok) == 1) Caravan_LoadLine(tok, f);
    fclose(f);
    f = fopen(path.c_str(), "w");
    ASSERT_NE(f, nullptr);
    Caravan_Save(f);
    fclose(f);
    std::string b;
    {
        std::ifstream in(path);
        b.assign((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    }
    EXPECT_EQ(a.find("caravan_good"), std::string::npos);
    EXPECT_EQ(a, b);
    Caravan_Reset();
}
#endif // RAYLIBGAME_UNIT_TESTS

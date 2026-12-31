// (#4176, board 8167) Tests only: what a dig gets when the 3D cell cap refuses it, in a deep lake with a cave below.
#ifdef RAYLIBGAME_UNIT_TESTS

#include "swe_tier.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdio>
#include <memory>

namespace {
using namespace swe;

constexpr int kSide = 64, kLayers = 16, kPit = 32, kCave0 = 24, kCave1 = 40;
constexpr int64_t kM = 1000000;          // 1 m in um: one layer, and 1 m of water on a 1 m column
constexpr int64_t kLevelUm = 13 * kM;    // 8 m of water over the lake floor at z = 5 m

struct After {
    int64_t cave = 0, pit = 0, refused = 0, cells = 0, lakeAtCorner = 0, caveAt40 = 0;
    bool boxAtPit = false;
};

// A lake over a floor whose top is at 5 m. Under the middle 16 x 16 columns lies a dry cave (air 1..3 m, roof 3..5 m,
// 512 m^3). The terrain is the ground after digging, as in DigStream (swe_tier.cpp): the dig is an empty event on the
// pit's column and, as it lands, the taking of the 4 m of water the fresh pit does not hold yet (Hybrid's terrain never
// changes). pitI: the dug column of row kPit, down to z = 1 (-1: no dig); in the cave's columns it holes the roof.
// caveInRock false: the cave is not in the columns (all rock under the lake floor, as a bed height alone gives it).
// caveInRock true: the cave's columns have their real rock: bed on the cave's floor, a roof over it, and no water (a 2D
// column has one amount, from its bed up, so it has no place for the lake above the roof).
After Scene(bool caveInRock, int pitI, int64_t maxCells3, int seconds) {
    const bool dig = pitI >= 0;
    Terrain3 t(kSide, kSide, kLayers);
    auto inCave = [&](int i, int j) { return caveInRock && i >= kCave0 && i < kCave1 && j >= kCave0 && j < kCave1; };
    auto isPit = [&](int i, int j) { return i == pitI && j == kPit; };
    for (int j = 0; j < kSide; ++j)
        for (int i = 0; i < kSide; ++i)
            for (int k = 0; k < 5; ++k) t.set(i, j, k, k == 0 || (!isPit(i, j) && (!inCave(i, j) || k >= 3)));
    Config c2;
    c2.tileSize = 16;
    TierConfig tc;
    tc.maxCells3 = maxCells3;
    Hybrid h(c2, Config3{}, t, tc);
    for (int j = 0; j < kSide; ++j)
        for (int i = 0; i < kSide; ++i)
            if (!inCave(i, j) || isPit(i, j)) h.setDepthUm(i, j, (int32_t)(kLevelUm - h.bedUm(i, j)));
    // the dig is received before the first evaluate, so its box (if any) opens before any water has moved on the 2D grid
    const int64_t apply = dig ? h.receiveDrop(pitI, kPit, pitI, kPit, 0) : -1;
    h.evaluate();
    const int64_t start = h.totalUm();
    int64_t taken = 0;
    int64_t caveAt40 = 0;
    for (int k = 0; k < 40 * seconds; ++k) {
        if (h.tickNo() == apply) taken = h.takeUm(pitI, kPit, 4 * kM);
        h.tick();
        if (k + 1 == 40) {
            for (int j = kCave0; j < kCave1; ++j)
                for (int i = kCave0; i < kCave1; ++i)
                    if (!isPit(i, j)) caveAt40 += h.columnWaterUm(i, j) - h.columnWaterAboveUm(i, j, 3 * kM);
        }
    }
    EXPECT_EQ(taken, dig ? 4 * kM : 0);
    EXPECT_EQ(h.totalUm(), start - taken) << "mass";
    EXPECT_EQ(h.massErrorUm(), 0);
    EXPECT_EQ(h.seamErrorUm(), 0);
    EXPECT_EQ(h.worstLedgerUm(), 0);
    After a;
    for (int j = kCave0; j < kCave1; ++j)
        for (int i = kCave0; i < kCave1; ++i)          // the water under the roof's underside, the pit's column aside
            if (!isPit(i, j)) a.cave += h.columnWaterUm(i, j) - h.columnWaterAboveUm(i, j, 3 * kM);
    a.caveAt40 = caveAt40;
    if (!caveInRock) { a.cave = 0; a.caveAt40 = 0; }   // no cave in the data: nothing is under a lake floor
    a.pit = dig ? h.columnWaterUm(pitI, kPit) : 0;
    a.lakeAtCorner = h.columnWaterUm(2, 2);
    a.refused = h.capRefusedEdits();
    a.cells = h.cells3();
    a.boxAtPit = dig && h.boxAt(pitI, kPit) >= 0;
    std::printf("[ cap fallback ] cave %s, pit column %d, cap %lld, %d s: pit %.2f m of water, lake %.2f m, under the cave roof %.1f m^3, "
                "%lld digs refused 3D, %lld 3D cells\n",
                caveInRock ? "in the rock data" : "not in the data", pitI, (long long)maxCells3, seconds,
                a.pit * 1e-6, a.lakeAtCorner * 1e-6, a.cave * 1e-6, (long long)a.refused, (long long)a.cells);
    return a;
}

// At the default cap the dig gets surface water only; the pit still fills level with the lake, mass exact.
TEST(SweCapFallback, RefusedDigStillFillsTheHole) {
    const After a = Scene(false, kPit, TierConfig{}.maxCells3, 120);
    EXPECT_EQ(a.refused, 1);
    EXPECT_FALSE(a.boxAtPit);
    EXPECT_EQ(a.cells, 0);
    EXPECT_NEAR((double)(a.pit - a.lakeAtCorner), 4.0 * kM, 0.05 * kM) << "one surface: the pit is 4 m deeper than the floor";
    EXPECT_GT(a.lakeAtCorner, 7.9 * kM);
}

// With the cave's rock in the columns, the uncapped 3D box is right: dry under a whole roof, wet through a hole in it.
TEST(SweCapFallback, UncappedBoxKeepsTheRoof) {
    const After beside = Scene(true, kCave0 - 4, 0, 5);
    EXPECT_TRUE(beside.boxAtPit);
    EXPECT_EQ(beside.cave, 0) << "a dig beside the cave: nothing under the roof";
    const After holed = Scene(true, kPit, 0, 5);
    EXPECT_TRUE(holed.boxAtPit);
    EXPECT_GT(holed.cave, 0) << "a dig through the roof";
}

// Cured by need-first (#6588): the cave's roofed tiles now go in 3D before the cap decides, so the roof holds.
// What is left (#5335): the water of the first ticks, before any box is open (69.7 m^3 from tick 2, constant after).
TEST(SweCapFallback, SurfaceWaterGoesThroughACaveRoof) {
    const After undug = Scene(true, -1, TierConfig{}.maxCells3, 120);
    EXPECT_LT(undug.cave, 100 * kM);
    EXPECT_LE(undug.cave, undug.caveAt40 + 1 * kM) << "the roof holds once the box is open (1 m^3 slack)";
    const After beside = Scene(true, kCave0 - 4, TierConfig{}.maxCells3, 120);
    EXPECT_EQ(beside.refused, 1);
    EXPECT_LT(beside.cave, 100 * kM);
    EXPECT_LE(beside.cave, beside.caveAt40 + 1 * kM) << "the roof holds once the box is open (1 m^3 slack)";
}

// (#4176, board 8889) A lake beside a dead-end tunnel in rock, bed 1 m, roof 4 m, lake level 8 m, and no 3D box: a cap of one cell
// refuses them all. What the 2D columns hold over the roof would stand inside the rock.
struct TunnelRun {
    std::unique_ptr<Hybrid> h;
    int64_t worstOver = 0;                // the most water over the roof in all tunnel columns, any tick, um
    static constexpr int kLakeEnd = 16, kEnd = 32, kJ0 = 6, kJ1 = 9;
    static constexpr int64_t kRoomUm = (int64_t)(kEnd - kLakeEnd) * (kJ1 - kJ0) * 3 * kM;
    static bool tunnel(int i, int j) { return i >= kLakeEnd && i < kEnd && j >= kJ0 && j < kJ1; }
    TunnelRun() {
        Terrain3 t(48, 16, 10);
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < 48; ++i)
                for (int k = 0; k < 10; ++k) t.set(i, j, k, i < kLakeEnd ? k < 3 : !tunnel(i, j) || k < 1 || k >= 4);
        TierConfig tc;
        tc.maxCells3 = 1;
        h = std::make_unique<Hybrid>(Config{}, Config3{}, t, tc);
        for (int j = 0; j < 16; ++j)
            for (int i = 0; i < kLakeEnd; ++i) h->setDepthUm(i, j, (int32_t)(5 * kM));
        h->evaluate();
    }
    int64_t held() const {
        int64_t um = 0;
        for (int j = kJ0; j < kJ1; ++j)
            for (int i = kLakeEnd; i < kEnd; ++i) um += h->columnWaterUm(i, j);
        return um;
    }
    void run(int ticks) {
        for (int n = 0; n < ticks; ++n) {
            h->tick();
            int64_t over = 0;
            for (int j = kJ0; j < kJ1; ++j)
                for (int i = kLakeEnd; i < kEnd; ++i) over += h->columnWaterAboveUm(i, j, 4 * kM);
            worstOver = std::max(worstOver, over);
        }
    }
};

TEST(SweCapFallback, RoofedTunnelHoldsBedToRoof) {
    TunnelRun t;
    const int64_t start = t.h->totalUm();
    t.run(40 * 60);
    std::printf("[ roof limit ] tunnel %.3f m^3 of %.1f, at most %.3f m^3 over the roof, lake %.3f m deep, %lld 3D cells\n", t.held() * 1e-6,
                TunnelRun::kRoomUm * 1e-6, t.worstOver * 1e-6, t.h->columnWaterUm(2, 2) * 1e-6, (long long)t.h->cells3());
    EXPECT_EQ(t.h->cells3(), 0);
    EXPECT_EQ(t.worstOver, 0) << "water inside the rock over the tunnel";
    EXPECT_GT(t.held(), TunnelRun::kRoomUm * 99 / 100) << "and the tunnel fills";
    EXPECT_EQ(t.h->totalUm(), start) << "what does not fit stays in the lake";
    EXPECT_EQ(t.h->massErrorUm(), 0);
    // the roof over one column at the lake dug away: that one rises to the lake, the others stay under theirs. Means over 40 s: the
    // lake still sloshes by 0.2 m
    t.h->setColumns({ { TunnelRun::kLakeEnd, 7, { { 0, kM } } } });
    double dug = 0, lake = 0;
    for (int n = 0; n < 2400; ++n) {
        t.h->tick();
        if (n < 800) continue;
        dug += (double)(t.h->bedUm(TunnelRun::kLakeEnd, 7) + t.h->columnWaterUm(TunnelRun::kLakeEnd, 7)) / 1600;
        lake += (double)(t.h->bedUm(TunnelRun::kLakeEnd - 1, 7) + t.h->columnWaterUm(TunnelRun::kLakeEnd - 1, 7)) / 1600;
    }
    std::printf("[ roof limit ] roof dug away: %.3f m, the lake beside it %.3f m (mean surfaces)\n", dug * 1e-6, lake * 1e-6);
    EXPECT_NEAR(dug, lake, 0.05 * kM);
    EXPECT_EQ(t.h->columnWaterAboveUm(TunnelRun::kLakeEnd + 1, 7, 4 * kM), 0);
    EXPECT_EQ(t.h->totalUm(), start);
}

}  // namespace

#endif

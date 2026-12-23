#ifdef RAYLIBGAME_UNIT_TESTS
// Board 7719/7743: does S0 stay stable on lakes of 100 m and more (seed 42 has 293)? The scene of #5653's
// SweHybrid.DeepLakeSettlesAfterADrop (a 24 x 24 m lake, 0.8 m dropped on 4 x 4 m, a 16 x 16 m box with 2D water on
// every side), at 100, 300 and 791 m, for 60 s; once as is, once with an outflow (a 5 m^3/s sink in a 2D column west
// of the box) beside the drop. Every 5 s: the box's size, kinetic energy, max |v|, awake rows and substeps per tick.
// "work" is the sum over ticks of substeps x awake rows x box width: cells computed, for comparing depths (no timing).
#include "swe_tier.h"

#include "jobsystem.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {

using namespace swe;

struct DeepResult {
    double keEarly = 0, keLate = 0, vLate = 0, vMax = 0, vAfter10 = 0, work = 0;
    bool held = true;
    int64_t mass = 0;
    uint64_t hash = 0;
};

// deepM: the simulated depth. bedM: rock under it, so (bedM + deepM) is the lake's depth and bedM the part a column
// would only count (the input-only working depth); 0: all of it simulated.
DeepResult DeepLake(const char* name, int deepM, int bedM, int64_t sinkMm3s, int seconds, JobSystem* js, bool print) {
    constexpr int n = 24;
    Terrain3 t(n, n, bedM + deepM + 4);
    for (int k = 0; k < bedM; ++k)
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) t.set(i, j, k, true);
    Config c2; c2.tileSize = 4;
    TierConfig tc; tc.tileSize = 4; tc.windowTicks = 1000000000;  // the box never demotes
    Hybrid h(c2, Config3{}, t, tc);
    h.setJobs(js);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) h.setDepthUm(i, j, deepM * 1000000 + 200000);
    h.evaluate();
    h.receiveDrop(10, 10, 13, 13, 800000);
    if (sinkMm3s) h.setSourceMm3s(1, 12, -sinkMm3s);
    DeepResult r;
    double keWin = 0, vWin = 0;
    for (int s = 1; s <= seconds * 40; ++s) {
        h.tick();
        r.held = r.held && h.boxCount() == 1 && h.cells()->nx() == 16 && h.cells()->ny() == 16;
        if (!h.hasBox()) break;
        const Cells& c = *h.cells();
        int64_t lim = std::min<int64_t>(c.cflLimitUs(), h.g.config().maxSubstepUs);
        const int64_t s2 = h.g.maxWaveSpeedUmS();
        if (s2 > 0) lim = std::min<int64_t>(lim, (int64_t)h.g.config().cflPermille * h.g.config().cellMm * 1000000ll / s2);
        const int64_t parts = (25000 + std::max<int64_t>(lim, 1) - 1) / std::max<int64_t>(lim, 1);
        r.work += (double)parts * c.awakeRows() * c.nx() * c.nz();   // a row is one y: nx x nz cells
        if (s % 10) continue;
        double ke = 0, vmax = 0;
        for (int k = 0; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i) {
                    double v2 = 0;
                    for (int a = 0; a < 3; ++a) { const double v = c.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    ke += 0.5 * v2 * c.fillUm(i, j, k) * 1e-6;
                    if (c.fillUm(i, j, k) >= 10000) vmax = std::max(vmax, std::sqrt(v2));
                }
        keWin = std::max(keWin, ke);
        vWin = std::max(vWin, vmax);
        r.vMax = std::max(r.vMax, vmax);
        if (s > 10 * 40) r.vAfter10 = std::max(r.vAfter10, vmax);
        if (s > 5 * 40 && s <= 10 * 40) r.keEarly = std::max(r.keEarly, ke);
        if (s > (seconds - 5) * 40) { r.keLate = std::max(r.keLate, ke); r.vLate = std::max(r.vLate, vmax); }
        if (s % 200 == 0) {
            if (print) {
                std::printf("[ deep ] %s t %3d s: boxes %d (first %d x %d x %d), KE %.4f, max |v| %.4f m/s, awake y-rows %d of %d, "
                            "awake 2D tiles %d, substeps/tick %lld, ledger error %lld um\n",
                            name, s / 40, h.boxCount(), c.nx(), c.ny(), c.nz(), keWin, vWin, c.awakeRows(), c.ny(),
                            h.g.awakeTiles(), (long long)parts, (long long)h.worstLedgerUm());
                std::fflush(stdout);
            }
            keWin = vWin = 0;
            if (vmax > 30) { r.held = false; break; }   // blown up: the numbers are in, do not grind on
        }
    }
    r.mass = h.worstLedgerUm();
    r.hash = h.stateHash();
    return r;
}

// The gates of #5653's test, plus a max speed under 1 m/s at the end.
void Check(const char* name, int deepM, int bedM, int64_t sinkMm3s) {
    JobSystem js4(4);
    const DeepResult r = DeepLake(name, deepM, bedM, sinkMm3s, 60, &js4, true);
    std::printf("[ deep ] %s result: max |v| %.4f m/s (all), %.4f (after 10 s), %.4f (last 5 s); KE %.4f (5-10 s), %.4f (last 5 s); box held %d; "
                "ledger error %lld um; work %.4g cells\n",
                name, r.vMax, r.vAfter10, r.vLate, r.keEarly, r.keLate, r.held ? 1 : 0, (long long)r.mass, r.work);
    EXPECT_TRUE(r.held) << "one box of 16 x 16 columns all along, no blow-up";
    EXPECT_GT(r.keEarly, 0);
    if (!sinkMm3s) EXPECT_LT(r.keLate, r.keEarly) << "the waves die away";
    EXPECT_LT(r.vLate, 1.0);
    EXPECT_EQ(r.mass, 0);
    if (!r.held) return;   // blown up: no thread runs
    JobSystem js8(8);
    const uint64_t h1 = DeepLake(name, deepM, bedM, sinkMm3s, 4, nullptr, false).hash;
    EXPECT_EQ(DeepLake(name, deepM, bedM, sinkMm3s, 4, &js4, false).hash, h1) << "4 threads";
    EXPECT_EQ(DeepLake(name, deepM, bedM, sinkMm3s, 4, &js8, false).hash, h1) << "8 threads";
}

constexpr int64_t kSink = 5000000000;  // 5 m^3/s

}  // namespace

// The reference of #5653 (40 m), for the relative cost.
TEST(SweDeepLake, D040Drop) { Check("40 m drop", 40, 0, 0); }
TEST(SweDeepLake, D100Drop) { Check("100 m drop", 100, 0, 0); }
TEST(SweDeepLake, D100Outflow) { Check("100 m outflow", 100, 0, kSink); }
TEST(SweDeepLake, D150Drop) { Check("150 m drop", 150, 0, 0); }
TEST(SweDeepLake, D200Drop) { Check("200 m drop", 200, 0, 0); }
TEST(SweDeepLake, D300Drop) { Check("300 m drop", 300, 0, 0); }
TEST(SweDeepLake, D300Outflow) { Check("300 m outflow", 300, 0, kSink); }
TEST(SweDeepLake, D791Drop) { Check("791 m drop", 791, 0, 0); }
TEST(SweDeepLake, D791Outflow) { Check("791 m outflow", 791, 0, kSink); }
// The input-only working depth: 30 m simulated on a flat bed, the other 70 m a counted number per column.
TEST(SweDeepLake, Working30Of100) { Check("100 m as 30 simulated + 70 counted", 30, 70, 0); }
TEST(SweDeepLake, Working30Of300) { Check("300 m as 30 simulated + 270 counted", 30, 270, 0); }
TEST(SweDeepLake, Working30Of791) { Check("791 m as 30 simulated + 761 counted", 30, 761, 0); }

#endif

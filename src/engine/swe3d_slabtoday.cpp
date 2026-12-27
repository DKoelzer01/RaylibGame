// DIAG (#6504), measuring only, never to be merged: case 3 of cure C (swe3d_cproto.cpp, Swe3C.BookSlab) with this branch's own Cells, for the
// table of board 13809: energy over time, highest water. Energy as in Swe3Receiver.DeadEndJetStaysNearLakeLevel, compressed water counted.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "swe3d.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {

void RunToday(const char* name, bool rock, double hump, int subUs, int ticks) {
    const int N = 12, nz = 42;
    swe::Config3 g; g.nx = g.ny = N; g.nz = nz; g.maxSubstepUs = subUs;
    if (subUs < 25000) { g.cflPermille /= 2; g.cflPressurePermille /= 2; }
    auto fillFor = [](double level, int k) { const double d = level - k; return d <= 0 ? 0 : (int32_t)std::llround((d <= 1 ? d : 1 + (d - 1) / 50) * 1e6); };
    auto inSlab = [](int x, int y) { return x >= 4 && x < 8 && y >= 4 && y < 8; };
    auto energy = [&](const swe::Cells& c, double& kin) {
        double e = 0; kin = 0;
        for (int k = 0; k < nz; ++k) for (int y = 0; y < N; ++y) for (int x = 0; x < N; ++x) {
            const double f = c.fillUm(x, y, k) * 1e-6, in = std::min(f, 1.0), over = f - in;
            e += 9.81 * (in * (k + in / 2) + over * (k + 1) + 50 * over * over / 2);
            for (int a = 0; a < 3; ++a) kin += f * std::pow(c.velE9(x, y, k, a) * 1e-9, 2) / 2;
        }
        return e + kin;
    };
    // the lake at rest at 35.9 m; the slab's cell is rock, its water stands 1 m higher over it (each run keeps its own water)
    swe::Cells c(g), flat(g);
    for (int x = 4; x < 8; ++x) for (int y = 4; y < 8; ++y) if (rock) { c.setSolid(x, y, 17, true); flat.setSolid(x, y, 17, true); }
    for (int k = 0; k < nz; ++k) for (int y = 0; y < N; ++y) for (int x = 0; x < N; ++x) {
        if (c.solid(x, y, k)) continue;
        c.setFillUm(x, y, k, fillFor(inSlab(x, y) && (k > 17 || !rock) ? 35.9 + hump : 35.9, k));
    }
    double lo = 35.8, hi = 37;                                         // the level at rest with the same water
    for (int it = 0; it < 60; ++it) {
        const double mid = (lo + hi) / 2;
        for (int k = 0; k < nz; ++k) for (int y = 0; y < N; ++y) for (int x = 0; x < N; ++x) if (!flat.solid(x, y, k)) flat.setFillUm(x, y, k, fillFor(mid, k));
        (flat.totalUm() < c.totalUm() ? lo : hi) = mid;
    }
    double kin = 0; const double eFlat = energy(flat, kin), e0 = energy(c, kin);
    std::printf("[ T ] %s: start %.3f, at rest %.3f at %.4f m (water %+lld um): the hump has %.3f to give\n", name, e0, eFlat, lo, (long long)(flat.totalUm() - c.totalUm()), e0 - eFlat);
    double most = 0, top = 0, late = 0, rise = 0, prev = 0;
    for (int s = 1; s <= ticks; ++s) {
        c.step(25000);
        const double e = energy(c, kin) - e0; most = std::max(most, e); rise = std::max(rise, e - prev); prev = e;
        double h = 0, low = 1e9;
        for (int x = 0; x < N; ++x) for (int y = 0; y < N; ++y) { double t = 0; for (int k = nz; k-- > 0 && t == 0;) if (c.fillUm(x, y, k) >= 10000) t = k + std::min(1.0, c.fillUm(x, y, k) * 1e-6); h = std::max(h, t); low = std::min(low, t); }
        top = std::max(top, h); if (s > 200) late = std::max(late, h);
        if (s <= 40 ? s % 4 == 0 : s <= 200 ? s % 40 == 0 : s % 200 == 0) std::printf("[ T ] %s t %.1f: energy %+.2f, moving %.2f, surface %.3f-%.3f\n", name, s * 0.025, e, kin, low, h);
    }
    std::printf("[ T ] %s: energy most %+.3f = %+.4f %% of the start, largest rise in 25 ms %.3f, end %+.3f; highest water %.3f, after 5 s %.3f; mass error %lld, substeps %lld\n",
                name, most, 100 * most / e0, rise, prev, top, late, (long long)c.massErrorUm(), (long long)c.substeps());
    EXPECT_EQ(c.massErrorUm(), 0);
}
TEST(Swe3Today, Slab) { RunToday("today slab", true, 1, 25000, 4000); }
// is it the case or the start state? the lake at rest, without and with the slab; the hump without the slab; half the step
TEST(Swe3Today, Controls) {
    RunToday("flat, no slab", false, 0, 25000, 400);
    RunToday("flat, slab", true, 0, 25000, 400);
    RunToday("hump, no slab", false, 1, 25000, 400);
    RunToday("hump 0.1 m, slab", true, 0.1, 25000, 400);
    RunToday("hump, slab, dt/2", true, 1, 12500, 400);
}

} // namespace
#endif

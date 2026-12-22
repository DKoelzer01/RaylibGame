// (#4176) S0 scenes A-D: see swe_reach.h.
#include "swe_reach.h"

#include "jobsystem.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace swe {

static constexpr double kPi = 3.14159265358979323846;

bool SaveReachField(const ReachField& f, const char* path) {
    FILE* fp = std::fopen(path, "wb");
    if (!fp) return false;
    const int32_t hd[3] = { f.nx, f.ny, f.cellMm };
    const double d[2] = { f.qM3s, f.slope };
    bool ok = std::fwrite(hd, sizeof hd, 1, fp) == 1 && std::fwrite(d, sizeof d, 1, fp) == 1 &&
              std::fwrite(f.bedUm.data(), 4, f.bedUm.size(), fp) == f.bedUm.size() &&
              std::fwrite(f.levelUm.data(), 4, f.levelUm.size(), fp) == f.levelUm.size();
    return std::fclose(fp) == 0 && ok;
}

bool LoadReachField(ReachField& out, const char* path) {
    FILE* fp = std::fopen(path, "rb");
    if (!fp) return false;
    int32_t hd[3] = {};
    double d[2] = {};
    // (pass n) the header validated: the grid size, the column size (1 cm .. 100 m) and a finite discharge and slope
    bool ok = std::fread(hd, sizeof hd, 1, fp) == 1 && std::fread(d, sizeof d, 1, fp) == 1 && hd[0] > 0 && hd[1] > 0 &&
              hd[0] <= 4096 && hd[1] <= 4096 && hd[2] >= 10 && hd[2] <= 100000 && std::isfinite(d[0]) && d[0] >= 0 &&
              std::isfinite(d[1]) && d[1] > 0;
    ReachField f;
    if (ok) {
        f.nx = hd[0]; f.ny = hd[1]; f.cellMm = hd[2]; f.qM3s = d[0]; f.slope = d[1];
        const size_t n = (size_t)f.nx * f.ny;
        f.bedUm.resize(n); f.levelUm.resize(n);
        ok = std::fread(f.bedUm.data(), 4, n, fp) == n && std::fread(f.levelUm.data(), 4, n, fp) == n;
    }
    std::fclose(fp);
    if (ok) out = std::move(f); // untouched on failure
    return ok;
}

std::unique_ptr<Grid> MakeSceneA(const ReachField& f, int spongeCols, int spongeRateE3, int spongeTauMs) {
    Config c;
    c.nx = f.nx; c.ny = f.ny; c.cellMm = f.cellMm;
    c.spongeCols[West] = c.spongeCols[East] = std::max(0, spongeCols);
    if (spongeRateE3 > 0) c.spongeRateE3 = spongeRateE3;
    if (spongeTauMs > 0) c.spongeTauMs = spongeTauMs;
    c.edge[East] = Edge::ManningOutflow;
    c.edgeSlopeE6[East] = std::max(1, (int)std::lround(f.slope * 1e6));
    auto g = std::make_unique<Grid>(c);
    for (int j = 0; j < f.ny; ++j)
        for (int i = 0; i < f.nx; ++i) {
            const size_t k = (size_t)j * f.nx + i;
            g->setBedUm(i, j, f.bedUm[k]);
            if (f.levelUm[k] != ReachField::kDryLevel && f.levelUm[k] > f.bedUm[k]) g->setDepthUm(i, j, f.levelUm[k] - f.bedUm[k]);
        }
    // the discharge over the wet west-edge columns by h^(5/3) (normal flow), the remainder on the deepest
    std::vector<double> w(f.ny, 0.0);
    double sw = 0;
    int deepest = -1;
    for (int j = 0; j < f.ny; ++j) {
        const double h = g->depthUm(0, j) * 1e-6;
        if (h <= 0) continue;
        w[j] = std::pow(h, 5.0 / 3.0); sw += w[j];
        if (deepest < 0 || g->depthUm(0, j) > g->depthUm(0, deepest)) deepest = j;
    }
    const int64_t q = (int64_t)std::llround(f.qM3s * 1e9);
    if (deepest >= 0 && q > 0) {
        int64_t given = 0;
        for (int j = 0; j < f.ny; ++j) {
            if (w[j] <= 0 || j == deepest) continue;
            const int64_t r = (int64_t)std::floor(q * (w[j] / sw));
            if (r > 0) { g->setSourceMm3s(0, j, r); given += r; }
        }
        g->setSourceMm3s(0, deepest, q - given);
    }
    return g;
}

void RaiseDam(Grid& g, int i, int32_t crestUm) {
    for (int ii = i; ii <= i + 1 && ii < g.nx(); ++ii)
        for (int j = 0; j < g.ny(); ++j)
            if (g.bedUm(ii, j) < crestUm) g.setBedUm(ii, j, crestUm);
}

std::unique_ptr<Grid> MakeSceneB(double qM3s) {
    Config c;
    c.nx = 70; c.ny = 60; c.cellMm = 1000;
    c.edge[East] = Edge::ManningOutflow;
    c.edgeSlopeE6[East] = 1000;
    auto g = std::make_unique<Grid>(c);
    for (int j = 0; j < 60; ++j)
        for (int i = 0; i < 70; ++i) {
            const bool basin = i >= 10 && i < 60 && j >= 5 && j < 55, channel = j >= 28 && j < 32;
            g->setBedUm(i, j, basin ? 0 : channel ? 3000000 : 6000000);
        }
    g->fillToLevelUm(3000000); // full to the sill
    const int64_t q = (int64_t)std::llround(qM3s * 1e9);
    for (int j = 28; j < 32; ++j) g->setSourceMm3s(0, j, j < 31 ? q / 4 : q - 3 * (q / 4));
    return g;
}

double AnalyticCentreM(int nx, int ny, double x) {
    const double A = ny / 8.0, L = nx / 4.0;
    return ny * 0.5 + (x < nx * 0.5 ? A * std::sin(2 * kPi * x / L) : 0.0); // two meanders, then straight
}

void AnalyticPier(int nx, int ny, int* pi, int* pj) { *pi = nx * 5 / 8; *pj = ny / 2 - 1; }

ReachField AnalyticReach(int nx, int ny) {
    ReachField f;
    f.nx = nx; f.ny = ny; f.slope = 0.001;
    f.bedUm.assign((size_t)nx * ny, 0);
    f.levelUm.assign((size_t)nx * ny, ReachField::kDryLevel);
    const double hw = 6.0, depth = 2.0, n = 0.03, A = ny / 8.0, L = nx / 4.0;
    int pi, pj;
    AnalyticPier(nx, ny, &pi, &pj);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const double x = i + 0.5, y = j + 0.5, top = 5.0 + f.slope * (nx - x);
            const double dydx = x < nx * 0.5 ? A * 2 * kPi / L * std::cos(2 * kPi * x / L) : 0.0;
            const double d = std::fabs(y - AnalyticCentreM(nx, ny, x)) / std::sqrt(1 + dydx * dydx);
            double bed = d < hw ? top - depth * (1 - (d / hw) * (d / hw)) : top + 0.3 * (d - hw);
            if (i >= pi && i < pi + 2 && j >= pj && j < pj + 2) bed = top + 3.0; // the pier
            const size_t k = (size_t)j * nx + i;
            f.bedUm[k] = (int32_t)std::lround(bed * 1e6);
            if (bed < top) f.levelUm[k] = (int32_t)std::lround(top * 1e6);
        }
    // Manning over the parabolic section, 1 cm strips: q = sum h^(5/3) sqrt(S) / n dy
    double q = 0;
    for (double y = -hw + 0.005; y < hw; y += 0.01) {
        const double h = depth * (1 - (y / hw) * (y / hw));
        q += std::pow(h, 5.0 / 3.0) * std::sqrt(f.slope) / n * 0.01;
    }
    f.qM3s = q;
    return f;
}

std::vector<int64_t> Surfaces(const Grid& g) {
    std::vector<int64_t> s((size_t)g.nx() * g.ny());
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) s[(size_t)j * g.nx() + i] = g.depthUm(i, j) > 0 ? g.surfaceUm(i, j) : INT64_MIN;
    return s;
}

int64_t MaxSurfaceChangeUm(const Grid& g, const std::vector<int64_t>& eta0) {
    int64_t worst = 0;
    for (int j = 0; j < g.ny(); ++j)
        for (int i = 0; i < g.nx(); ++i) {
            const int64_t e0 = eta0[(size_t)j * g.nx() + i];
            if (e0 == INT64_MIN || g.depthUm(i, j) <= 0) continue;
            worst = std::max<int64_t>(worst, std::llabs(g.surfaceUm(i, j) - e0));
        }
    return worst;
}

bool SpinUp::run(Grid& g, int budget) {
    auto in = [&] { return g.ledger().sourced; };
    auto out = [&] { return g.ledger().leftEdges; };
    for (int q = 0; q < budget && !settled && ticks < maxTicks; ++q) {
        if (ticks % windowTicks == 0) { in0 = in(); out0 = out(); sp0 = g.ledger().spongeIn - g.ledger().spongeOut; }
        g.step(25000);
        ++ticks;
        if (ticks % windowTicks != 0) continue;
        ++windows;
        const int64_t vi = in() - in0, vo = out() - out0;
        const double m3 = (double)g.config().cellMm * g.config().cellMm * 1e-12, secs = windowTicks * 0.025;
        inM3s = vi * m3 / secs; outM3s = vo * m3 / secs;
        spongeNetM3s = (g.ledger().spongeIn - g.ledger().spongeOut - sp0) * m3 / secs;
        const int64_t vs = g.ledger().spongeIn - g.ledger().spongeOut - sp0;
        if (ticks >= minTicks && vi > 0 && std::llabs(vo - vi) * 1000 <= (int64_t)tolPermille * vi &&
            std::llabs(vs) * 1000 <= (int64_t)tolPermille * vi)
            settled = true;
    }
    return settled || ticks >= maxTicks;
}

const char* BenchDModeName(int mode) {
    return mode == 0 ? "pass d parts, grids in turn" : mode == 1 ? "chunked parts, grids in turn" : "chunked parts, grids at once";
}

BenchD RunBenchD(const ReachField& f, int damI, int threads, int ticks, int mode) {
    BenchD r;
    std::unique_ptr<JobSystem> js = threads > 1 ? std::make_unique<JobSystem>((unsigned)(threads - 1)) : nullptr;
    auto a = MakeSceneA(f);
    auto b = MakeSceneB(2.0);
    auto c = MakeSceneA(f);
    const int dj = f.ny / 2;
    RaiseDam(*c, damI, (int32_t)std::min<int64_t>(INT32_MAX, c->surfaceUm(damI, dj) + 800000));
    Grid* g[3] = { a.get(), b.get(), c.get() };
    for (int k = 0; k < 3; ++k) { g[k]->setJobs(js.get()); g[k]->setProf(&r.prof[k]); g[k]->setFixedParts(mode == 0); }
    const auto t0 = std::chrono::steady_clock::now();
    for (int t = 0; t < ticks; ++t) {
        if (mode == 2) StepGrids(g, 3, 25000, js.get());
        else for (Grid* x : g) x->step(25000);
    }
    r.msPerTick = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() / std::max(1, ticks);
    r.hash = a->stateHash() ^ (b->stateHash() * 3) ^ (c->stateHash() * 7);
    for (Grid* x : g) r.massErr = std::max<int64_t>(r.massErr, std::llabs(x->massErrorUm()));
    r.awakeA = a->awakeTiles();
    r.awakeC = c->awakeTiles();
    return r;
}

std::string BenchDReport(const BenchD& r, int threads, int ticks) {
    static const char* kPass[5] = { "velocity", "momentum", "outflow", "transfer", "columns" };
    const double T = std::max(1, ticks), tickUs = r.msPerTick * 1000.0;
    std::string out;
    char line[512];
    auto put = [&](const char* fmt, auto... v) { std::snprintf(line, sizeof line, fmt, v...); out += line; out += '\n'; };
    StepProf all;
    for (const StepProf& p : r.prof) all.add(p);
    put("[benchD] %d thread(s): %.3f ms/tick; substeps/tick A %.2f B %.2f C %.2f; fork-joins/tick %.1f; tiles/substep A %.0f B %.0f C %.0f",
        threads, r.msPerTick, r.prof[0].substeps / T, r.prof[1].substeps / T, r.prof[2].substeps / T, all.forkJoins / T,
        r.prof[0].substeps ? (double)r.prof[0].tilesProc / r.prof[0].substeps : 0.0,
        r.prof[1].substeps ? (double)r.prof[1].tilesProc / r.prof[1].substeps : 0.0,
        r.prof[2].substeps ? (double)r.prof[2].tilesProc / r.prof[2].substeps : 0.0);
    for (int g = 0; g < 3; ++g) {
        const StepProf& p = r.prof[g];
        const double passes = std::max<int64_t>(1, p.substeps * 5);
        put("[benchD]   grid %c: step %.1f us/tick (%.0f%% of the tick); parts/pass %.1f, tiles/part %.1f, threads used/pass %.2f",
            "ABC"[g], p.stepNs / 1e3 / T, 100.0 * p.stepNs / 1e3 / T / tickUs, p.partsRun / passes,
            p.partsRun ? (double)p.tilesProc * 5 / p.partsRun : 0.0, p.threadsUsed / passes);
    }
    double wallSum = 0, busySum = 0;
    for (int k = 0; k < 5; ++k) {
        const double w = all.wallNs[k] / 1e3 / T, bz = all.busyNs[k] / 1e3 / T;
        wallSum += w; busySum += bz;
        put("[benchD]   pass %-8s wall %7.1f us/tick  busy %7.1f  longest part %6.1f  start lag %5.1f  join %5.1f  barrier wait %7.1f thread-us (%.0f%%)",
            kPass[k], w, bz, all.maxPartNs[k] / 1e3 / T, all.startLagNs[k] / 1e3 / T, all.joinNs[k] / 1e3 / T,
            w * threads - bz, w > 0 ? 100.0 * (w * threads - bz) / (w * threads) : 0.0);
    }
    const double build = all.buildNs / 1e3 / T, led = all.ledgerNs / 1e3 / T, cfl = all.cflNs / 1e3 / T;
    const double other = tickUs - wallSum - build - led - cfl;
    put("[benchD]   passes %.1f us (%.0f%%), busy %.1f thread-us (parallel efficiency %.0f%%); serial: build %.1f us (%.1f%%), "
        "ledger+sources %.1f (%.1f%%), cfl %.1f (%.1f%%), other %.1f (%.1f%%)",
        wallSum, 100.0 * wallSum / tickUs, busySum, wallSum > 0 ? 100.0 * busySum / (wallSum * threads) : 0.0, build,
        100.0 * build / tickUs, led, 100.0 * led / tickUs, cfl, 100.0 * cfl / tickUs, other, 100.0 * other / tickUs);
    return out;
}

} // namespace swe

#ifdef RAYLIBGAME_UNIT_TESTS
#include "jobsystem.h"
#include "swe_tier.h"
#include <time.h>
#include <gtest/gtest.h>
#include <chrono>
#include <cstdio>
#include <string>
#include <cstdlib>

namespace {
using namespace swe;
constexpr double kPi = 3.14159265358979323846;

// The pop gate (S0: under 1 cm in the first 2 s) from the field's level. The 25 edge columns at each end are left out:
// the reach starts at rest (u = 0) while both boundaries run at full rate from tick 1: the west source piles q into the
// Wall-bounded column 0 (it cannot drain east until the 1 mm/m surface gradient has built a velocity, spin-up ~2 min),
// and the east Manning rating curve (swe.cpp edgeQ) leaves at the normal-flow rate before any flow has arrived. The
// waves travel sqrt(g h) ~ 4.4 m/s in 2 m water: ~9 m in 2 s. A_EdgePopByDistance measures the bands (10 out: 13.0 mm).
TEST(SweReach, A_NoPopFirstTwoSeconds) {
    const ReachField f = AnalyticReach(320, 320);
    auto g = MakeSceneA(f);
    const std::vector<int64_t> eta0 = Surfaces(*g);
    for (int t = 0; t < 80; ++t) g->step(25000);
    std::vector<int64_t> inner = eta0;
    for (int j = 0; j < g->ny(); ++j)
        for (int i = 0; i < g->nx(); ++i) if (i < 25 || i >= g->nx() - 25) inner[(size_t)j * g->nx() + i] = INT64_MIN;
    const int64_t pop = MaxSurfaceChangeUm(*g, inner), popAll = MaxSurfaceChangeUm(*g, eta0);
    std::printf("[ swe A ] analytic reach 320 x 320, q %.2f m^3/s: pop in 2 s %.2f mm inside, %.2f mm with the edge columns\n",
                f.qM3s, pop * 1e-3, popAll * 1e-3);
    EXPECT_LT(pop, 10000) << "gate: pop under 1 cm in the first 2 s";
    EXPECT_EQ(g->massErrorUm(), 0);
}

// (#4176) Why the edge columns pop, measured: signed surface change from eta0 (um) by distance from the nearest x edge.
TEST(SweReach, A_EdgePopByDistance) {
    const ReachField f = AnalyticReach(320, 320);
    auto g = MakeSceneA(f);
    const std::vector<int64_t> eta0 = Surfaces(*g);
    const int nx = g->nx(), ny = g->ny(), kD = 26;
    struct Band { int64_t v = 0; int tick = 0, col = -1; };
    Band rise[kD][2], fall[kD][2]; // [dist][0 west, 1 east], um, signed
    for (int t = 1; t <= 80; ++t) {
        g->step(25000);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const int dist = std::min(i, nx - 1 - i);
                if (dist >= kD || g->depthUm(i, j) <= 0 || eta0[(size_t)j * nx + i] == INT64_MIN) continue;
                const int64_t d = g->surfaceUm(i, j) - eta0[(size_t)j * nx + i];
                const int s = i < nx / 2 ? 0 : 1;
                if (d > rise[dist][s].v) rise[dist][s] = { d, t, j * nx + i };
                if (d < fall[dist][s].v) fall[dist][s] = { d, t, j * nx + i };
            }
    }
    for (int dist : { 0, 5, 10, 25 })
        for (int s = 0; s < 2; ++s) {
            const Band& R = rise[dist][s], &F = fall[dist][s];
            std::printf("[ swe A edge ] dist %d %s: rise %+.2f mm tick %d col (%d, %d), fall %+.2f mm tick %d col (%d, %d)\n",
                        dist, s ? "east" : "west", R.v * 1e-3, R.tick, R.col % nx, R.col / nx,
                        F.v * 1e-3, F.tick, F.col % nx, F.col / nx);
        }
    EXPECT_GT(rise[0][0].v, 0) << "west edge rises: the source piles into column 0";
    EXPECT_LT(fall[0][1].v, 0) << "east edge falls: the rating curve drains it from tick 1";
}

// (#4176 m) The sponge (Config::spongeCols, 10 columns at the west and east edges of A): mass exact with its terms in
// the ledger, and the same state and hash on 1, 4 and 8 threads.
TEST(SweReach, A_SpongeMassExactThreads) {
    const ReachField f = AnalyticReach(192, 64);
    uint64_t ref = 0;
    for (int threads : { 1, 4, 8 }) {
        std::unique_ptr<JobSystem> js = threads > 1 ? std::make_unique<JobSystem>(threads - 1) : nullptr;
        auto g = MakeSceneA(f, 10);
        g->setJobs(js.get());
        for (int t = 0; t < 1200; ++t) g->step(25000);
        EXPECT_EQ(g->massErrorUm(), 0) << threads;
        EXPECT_GT(g->ledger().spongeIn, 0) << "the sponge acted";
        EXPECT_GT(g->ledger().spongeOut, 0) << "the sponge acted";
        if (threads == 1) ref = g->stateHash(); else EXPECT_EQ(g->stateHash(), ref) << threads;
        if (threads == 1)
            std::printf("[ swe A sponge ] 192 x 64, 30 s: sponge in %.3f out %.3f m^3, hash %016llx\n", g->ledger().spongeIn * 1e-6,
                        g->ledger().spongeOut * 1e-6, (unsigned long long)ref);
    }
}

// (#4176 m, n) The spin-up with the sponge settles (outflow within 2% of the inflow, sponge net within 2%), mass exact.
// Pass m's A_SpongeSpunUpPopStudy ran this on 320 x 320 for up to 30 min of sim in the unit binary (minutes at -O1); the
// pop measurements after the spin-up are studies now (A_FieldFilePopStudy / A_PopSeriesStudy with SWE_REACH_FILE=analytic
// or a dumped field), and the pop gate itself is the scenario water/swe-bench-d's (the planet reach, under 10 mm).
TEST(SweReach, A_SpongeSpinUpSettles) {
    const ReachField f = AnalyticReach(192, 64);
    JobSystem js(3);
    auto g = MakeSceneA(f, 10);
    g->setJobs(&js);
    SpinUp su;
    su.maxTicks = 40 * 600; // 10 min of sim at most
    su.run(*g, su.maxTicks);
    std::printf("[ swe A spin-up ] 192 x 64, sponge 10: %s after %.0f s (in %.3f, out %.3f m^3/s, sponge net %+.4f)\n",
                su.settled ? "settled" : "NOT settled", su.ticks * 0.025, su.inM3s, su.outM3s, su.spongeNetM3s);
    EXPECT_TRUE(su.settled);
    EXPECT_EQ(g->massErrorUm(), 0);
}

// (#4176 m, n) The field the pop studies read: SWE_REACH_FILE names a file written by water/swe-bench-d
// (RAYLIBGAME_SWE_REACH_DUMP=<file>), or "analytic" for the 320 x 320 analytic reach. Pass m on the analytic reach: the
// inner pop after the spin-up stays 2-44 mm in every 2 s window, at the bank step x = 160 where AnalyticReach's
// cross-section stops following its meander (nx / 2), with or without the sponge (10: 45 mm, 0: 28 mm): a fixture
// artifact in the interior, not an edge effect. Unset: the studies skip (a 320 x 320 spin-up is minutes at -O1).
static bool StudyField(ReachField& f) {
    const char* path = std::getenv("SWE_REACH_FILE");
    if (!path) return false;
    if (std::string(path) == "analytic") { f = AnalyticReach(320, 320); return true; }
    return LoadReachField(f, path);
}

// (#4176 m) The planet reach of water/swe-bench-d (or the analytic one; SWE_REACH_FILE: see StudyField): A's spin-up and
// inner pop with sponge 10 and 0 (SWE_SPONGES), and where the worst column is. Skipped without SWE_REACH_FILE.
TEST(SweReach, A_FieldFilePopStudy) {
    ReachField f;
    if (!StudyField(f)) GTEST_SKIP() << "a study: SWE_REACH_FILE=<file>|analytic (unset or unreadable)";
    const char* sp = std::getenv("SWE_SPONGES");
    std::vector<int> sponges;
    for (const char* c = sp ? sp : "10,0"; *c;) { sponges.push_back(std::atoi(c)); while (*c && *c != ',') ++c; if (*c) ++c; }
    const int rate = std::getenv("SWE_SPONGE_RATE") ? std::atoi(std::getenv("SWE_SPONGE_RATE")) : 0;
    const int tau = std::getenv("SWE_SPONGE_TAU") ? std::atoi(std::getenv("SWE_SPONGE_TAU")) : 0;
    JobSystem js(3);
    for (int sponge : sponges) {
        auto g = MakeSceneA(f, sponge, rate, tau);
        g->setJobs(&js);
        SpinUp su;
        if (const char* m = std::getenv("SWE_SPIN_MIN")) su.minTicks = std::atoi(m) * 40; // seconds
        su.run(*g, su.maxTicks);
        std::vector<int64_t> eta0 = Surfaces(*g);
        // the 2 s change by distance from the nearest x edge: worst in bands
        int64_t worstBand[8] = {}; // dist 0-4, 5-9, 10-14, 15-24, 25-49, 50-99, 100+, all
        for (int t = 0; t < 80; ++t) g->step(25000);
        int wi = -1, wj = -1, n1 = 0;
        int64_t pop = 0;
        for (int j = 0; j < g->ny(); ++j)
            for (int i = 0; i < g->nx(); ++i) {
                const int64_t e0 = eta0[(size_t)j * g->nx() + i];
                if (e0 == INT64_MIN || g->depthUm(i, j) <= 0) continue;
                const int64_t d = std::llabs(g->surfaceUm(i, j) - e0);
                const int dist = std::min(i, g->nx() - 1 - i);
                const int b = dist < 5 ? 0 : dist < 10 ? 1 : dist < 15 ? 2 : dist < 25 ? 3 : dist < 50 ? 4 : dist < 100 ? 5 : 6;
                worstBand[b] = std::max(worstBand[b], d);
                if (dist < 25) continue;
                if (d > 10000) ++n1;
                if (d > pop) { pop = d; wi = i; wj = j; }
            }
        std::printf("[ swe A file ] rate %d tau %d ", rate, tau);
        std::printf("[ swe A file ] sponge %d: %s after %.0f s (in %.3f, out %.3f m^3/s, sponge net %+.4f), inner pop %.2f mm at (%d, %d) "
                    "depth %.3f m speed %.2f m/s, %d over 1 cm; by edge distance 0-4 / 5-9 / 10-14 / 15-24 / 25-49 / 50-99 / 100+: "
                    "%.1f / %.1f / %.1f / %.1f / %.1f / %.1f / %.1f mm; mass error %lld\n",
                    sponge, su.settled ? "settled" : "NOT settled", su.ticks * 0.025, su.inM3s, su.outM3s, su.spongeNetM3s, pop * 1e-3,
                    wi, wj, wi >= 0 ? g->depthUm(wi, wj) * 1e-6 : 0.0, wi >= 0 ? g->speedMmS(wi, wj) * 1e-3 : 0.0, n1,
                    worstBand[0] * 1e-3, worstBand[1] * 1e-3, worstBand[2] * 1e-3, worstBand[3] * 1e-3, worstBand[4] * 1e-3,
                    worstBand[5] * 1e-3, worstBand[6] * 1e-3, (long long)g->massErrorUm());
        EXPECT_EQ(g->massErrorUm(), 0);
    }
}

// (#4176 m) Is A's inner pop after the spin-up an edge effect or the interior's own unsteadiness? The 2 s change of the
// inner columns in 30 successive 2 s windows after the spin-up (SWE_REACH_FILE: see StudyField), with where it is.
TEST(SweReach, A_PopSeriesStudy) {
    ReachField f;
    if (!StudyField(f)) GTEST_SKIP() << "a study: SWE_REACH_FILE=<file>|analytic (unset or unreadable)";
    const int sponge = std::getenv("SWE_SPONGES") ? std::atoi(std::getenv("SWE_SPONGES")) : 0;
    JobSystem js(3);
    auto g = MakeSceneA(f, sponge);
    g->setJobs(&js);
    SpinUp su;
    su.run(*g, su.maxTicks);
    std::printf("[ swe A series ] sponge %d: %s after %.0f s\n", sponge, su.settled ? "settled" : "NOT settled", su.ticks * 0.025);
    for (int w = 0; w < 30; ++w) {
        const std::vector<int64_t> eta0 = Surfaces(*g);
        for (int t = 0; t < 80; ++t) g->step(25000);
        int wi = -1, wj = -1, n1 = 0;
        int64_t pop = 0;
        for (int j = 0; j < g->ny(); ++j)
            for (int i = 25; i < g->nx() - 25; ++i) {
                const int64_t e0 = eta0[(size_t)j * g->nx() + i];
                if (e0 == INT64_MIN || g->depthUm(i, j) <= 0) continue;
                const int64_t d = std::llabs(g->surfaceUm(i, j) - e0);
                if (d > 10000) ++n1;
                if (d > pop) { pop = d; wi = i; wj = j; }
            }
        std::printf("[ swe A series ] window %2d: %.2f mm at (%d, %d) depth %.3f speed %.2f bed %.3f, %d over 1 cm\n", w, pop * 1e-3, wi, wj,
                    wi >= 0 ? g->depthUm(wi, wj) * 1e-6 : 0.0, wi >= 0 ? g->speedMmS(wi, wj) * 1e-3 : 0.0,
                    wi >= 0 ? g->bedUm(wi, wj) * 1e-6 : 0.0, n1);
    }
}

// Currents follow the bends (the flow's direction at a crossing within 15 degrees of the channel's), and behind the pier
// the flow stops or turns back (an eddy: the slowest x-velocity in the 4 m behind it under a quarter of the free stream).
TEST(SweReach, A_CurrentsFollowBendsEddyBehindPier) {
    const int nx = 192, ny = 64;
    auto g = MakeSceneA(AnalyticReach(nx, ny));
    for (int t = 0; t < 400 * 40; ++t) g->step(25000);
    EXPECT_EQ(g->massErrorUm(), 0);
    const double L = nx / 4.0, A = ny / 8.0;
    double worstDeg = 0;
    for (double x : { L / 2, L, 1.5 * L }) { // the crossings, where the channel runs steepest across x
        const int i = (int)x, j = (int)AnalyticCentreM(nx, ny, i + 0.5);
        const double want = std::atan(A * 2 * kPi / L * std::cos(2 * kPi * (i + 0.5) / L)) * 180 / kPi;
        const double got = std::atan2((double)g->velYMmS(i, j), (double)g->velXMmS(i, j)) * 180 / kPi;
        std::printf("[ swe A ] crossing x %d: flow %.1f deg at %.2f m/s, channel %.1f deg\n", i, got, g->speedMmS(i, j) * 1e-3, want);
        worstDeg = std::max(worstDeg, std::fabs(got - want));
    }
    EXPECT_LT(worstDeg, 15.0) << "currents follow the bends";
    int pi, pj;
    AnalyticPier(nx, ny, &pi, &pj);
    const double free = g->velXMmS(pi - 8, pj) * 1e-3;
    double minU = 1e9;
    for (int i = pi + 2; i < pi + 6; ++i)
        for (int j = pj; j < pj + 2; ++j) minU = std::min(minU, g->velXMmS(i, j) * 1e-3);
    double side = g->velXMmS(pi + 3, pj - 3) * 1e-3;
    std::printf("[ swe A ] pier: free stream %.3f m/s, slowest behind it %.3f m/s, beside it %.3f m/s\n", free, minU, side);
    EXPECT_GT(free, 0.3);
    EXPECT_LT(minU, 0.25 * free) << "an eddy (or dead water) behind the pier";
}

// B: the reservoir passes what it is given once steady; at 0 it stays at rest to the bit. 0.5 m^3/s fills its 2500 m^2
// for a long time (out 0.39 after 2400 s, pass c): reported, only checked to be on its way.
TEST(SweReach, B_ReservoirThroughflow) {
    for (double q : { 0.0, 0.5, 2.0, 10.0 }) {
        auto g = MakeSceneB(q);
        const uint64_t h0 = g->stateHash();
        const int secs = q == 0 ? 400 : q < 1 ? 1200 : 2400;
        int64_t outAt = 0;
        for (int t = 0; t < secs * 40; ++t) {
            g->step(25000);
            if (t + 1 == (secs - 300) * 40) outAt = g->ledger().leftEdges;
        }
        const double qOut = (g->ledger().leftEdges - outAt) * 1e-6 / 300.0;
        std::printf("[ swe B ] reservoir q %.1f m^3/s: out %.3f m^3/s over the last 300 s, level %.4f m (sill 3 m)\n", q, qOut,
                    g->surfaceUm(35, 30) * 1e-6);
        EXPECT_EQ(g->massErrorUm(), 0);
        if (q == 0) { EXPECT_EQ(g->stateHash(), h0) << "a full reservoir with no throughflow stays at rest"; continue; }
        if (q < 1) EXPECT_GT(qOut, 0.3 * q) << "filling toward its throughflow";
        else EXPECT_NEAR(qOut, q, 0.05 * q) << "steady throughflow";
    }
}

// C: a dam (0.8 m over the level) raised across the settled reach, downstream of the pier: when the probe 30 m below it
// first differs by 1 cm from the same reach without the dam.
TEST(SweReach, C_DamTravelTime) {
    const int nx = 192, ny = 64;
    auto a = MakeSceneA(AnalyticReach(nx, ny));
    for (int t = 0; t < 300 * 40; ++t) a->step(25000);
    Grid c = *a;
    const int di = nx * 3 / 4, pj = ny / 2, probe = di + 30;
    RaiseDam(c, di, (int32_t)(a->surfaceUm(di, pj) + 800000));
    double tArrive = -1;
    for (int t = 0; t < 120 * 40 && tArrive < 0; ++t) {
        a->step(25000); c.step(25000);
        if (std::llabs(c.surfaceUm(probe, pj) - a->surfaceUm(probe, pj)) > 10000) tArrive = (t + 1) / 40.0;
    }
    const double h = a->depthUm(probe, pj) * 1e-6, u = a->velXMmS(probe, pj) * 1e-3;
    std::printf("[ swe C ] dam at x %d: the change reaches x %d after %.2f s (30 m / (u + sqrt(g h)) = %.2f s, h %.2f m, u %.2f)\n",
                di, probe, tArrive, 30.0 / (u + std::sqrt(9.81 * h)), h, u);
    EXPECT_GT(tArrive, 0) << "the dam's drawdown reaches downstream";
    EXPECT_NEAR(tArrive, 30.0 / (u + std::sqrt(9.81 * h)), 0.5 * 30.0 / (u + std::sqrt(9.81 * h)));
    EXPECT_EQ(c.massErrorUm(), 0);
}

// D: A (320 x 320), B (2 m^3/s) and C together on 1, 4 and 8 threads: identical hashes; ms per tick printed (the gate,
// 8 ms at -O3, is measured by the game-side bench, scenario water/swe-bench-d).
TEST(SweReach, D_AllThreeHashesAndTiming) {
    // (#4176 e) threads in all (caller + pool workers) for the three modes (RunBenchD), interleaved 3 times so that a
    // busy machine's noise falls on all of them alike; the best of 3 is reported, with the breakdown of the last round.
    const ReachField f = AnalyticReach(320, 320);
    const int ticks = 200, kT[5] = { 1, 2, 4, 6, 8 };
    uint64_t ref = 0;
    double best[3][5];
    for (auto& r : best) for (double& x : r) x = 1e30;
    for (int rep = 0; rep < 3; ++rep)
        for (int t = 0; t < 5; ++t)
            for (int mode : { 0, 1, 2 }) {
                const BenchD r = RunBenchD(f, 240, kT[t], ticks, mode);
                best[mode][t] = std::min(best[mode][t], r.msPerTick);
                if (rep == 2)
                    std::printf("[ swe D ] %s, %d threads: %.2f ms per 25 ms tick (unit-test build), hash %016llx\n%s",
                                BenchDModeName(mode), kT[t], r.msPerTick, (unsigned long long)r.hash, BenchDReport(r, kT[t], ticks).c_str());
                EXPECT_EQ(r.massErr, 0);
                if (rep == 0 && t == 0 && mode == 0) ref = r.hash; else EXPECT_EQ(r.hash, ref) << kT[t] << " " << mode;
            }
    for (int mode = 0; mode < 3; ++mode)
        std::printf("[ swe D ] best of 3, %-30s: 1 / 2 / 4 / 6 / 8 threads %.2f / %.2f / %.2f / %.2f / %.2f ms (x%.2f at 4, x%.2f at 8)\n",
                    BenchDModeName(mode), best[mode][0], best[mode][1], best[mode][2], best[mode][3], best[mode][4],
                    best[mode][0] / best[mode][2], best[mode][0] / best[mode][4]);
}

// (#4176, user board 6468 item 2) The S0 speed gate on the hybrid (swe_tier.h Hybrid), not on swe::Grid as D above:
// a released river reach, a dug canal and the 50 m reservoir, ticked together. Beds are whole metres (Hybrid's rule),
// each column rock from the bottom to its bed. The reach is the planet's when SWE_REACH_FILE names a dump of it
// (scenario water/swe-bench-d, RAYLIBGAME_SWE_REACH_DUMP), else AnalyticReach. SWE_HYBRID_TICKS (default 8, a smoke
// run), SWE_HYBRID_WARM (ticks stepped before the timing, default 200: the fall needs ~100 to start),
// SWE_HYBRID_REPS (default 1). A fourth scene, the same reach with a fall into it (HybridFall), is the one that must
// run in 3D (asserted on every timed tick); the gate set is fall + canal + reservoir, the 2D reach's set is printed
// beside it. The 8 ms gate is for -O3: printed, not asserted.
struct HybridBenchScene {
    const char* name;
    std::unique_ptr<Hybrid> h;
    int nz = 0;
};

// bedM: whole metres, j * nx + i; levelUm: the water surface at the start (kDryLevel: none)
HybridBenchScene MakeHybridScene(const char* name, int nx, int ny, const std::vector<int>& bedM,
                                 const std::vector<int32_t>& levelUm, int slopeE6) {
    Config c2;
    c2.nx = nx; c2.ny = ny; c2.cellMm = 1000;
    c2.edge[East] = Edge::ManningOutflow;
    c2.edgeSlopeE6[East] = slopeE6;
    const int nz = *std::max_element(bedM.begin(), bedM.end()) + 8;
    Terrain3 t(nx, ny, nz);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
            for (int k = 0; k < bedM[(size_t)j * nx + i]; ++k) t.set(i, j, k, true);
    auto h = std::make_unique<Hybrid>(c2, Config3{}, t, TierConfig{});
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const int32_t lvl = levelUm[(size_t)j * nx + i];
            if (lvl != ReachField::kDryLevel && lvl > h->bedUm(i, j)) h->setDepthUm(i, j, (int32_t)(lvl - h->bedUm(i, j)));
        }
    return { name, std::move(h), nz };
}

HybridBenchScene HybridReach(const ReachField& f) {
    std::vector<int> bed(f.bedUm.size());
    for (size_t k = 0; k < bed.size(); ++k) bed[k] = std::max(0, (int)std::lround(f.bedUm[k] * 1e-6));
    HybridBenchScene s = MakeHybridScene("reach", f.nx, f.ny, bed, f.levelUm, std::max(1, (int)std::lround(f.slope * 1e6)));
    // the discharge over the wet west-edge columns by h^(5/3), as MakeSceneA
    std::vector<double> w(f.ny, 0.0);
    double sw = 0;
    int deepest = -1;
    for (int j = 0; j < f.ny; ++j) {
        const double h = s.h->g.depthUm(0, j) * 1e-6;
        if (h <= 0) continue;
        w[j] = std::pow(h, 5.0 / 3.0); sw += w[j];
        if (deepest < 0 || s.h->g.depthUm(0, j) > s.h->g.depthUm(0, deepest)) deepest = j;
    }
    EXPECT_GE(deepest, 0) << "the reach has no water at its inflow";
    const int64_t q = (int64_t)std::llround(f.qM3s * 1e9);
    if (deepest >= 0 && q > 0) {
        int64_t given = 0;
        for (int j = 0; j < f.ny; ++j) {
            if (w[j] <= 0 || j == deepest) continue;
            const int64_t r = (int64_t)std::floor(q * (w[j] / sw));
            if (r > 0) { s.h->setSourceMm3s(0, j, r); given += r; }
        }
        s.h->setSourceMm3s(0, deepest, q - given);
    }
    return s;
}

// The reach with a fall into it: a walled 4 m wide L-shaped flume, its floor 6 m above the river. Its last leg runs 14 m
// south to the north bank of the wet channel at columns 3 nx / 4 ..; its first leg comes 20 m from the west, so that the
// source (8 m^3/s) is not in the lip's tile column (Hybrid keeps a running source's tile column in 2D). 0.7 m of water
// in it at the start.
HybridBenchScene HybridFall(const ReachField& f) {
    ReachField g = f;
    const int i0 = f.nx * 3 / 4, len = 14, west = 20;
    int jb = 0;
    while (jb < f.ny && f.levelUm[(size_t)jb * f.nx + i0] == ReachField::kDryLevel) ++jb;
    if (jb >= f.ny || jb < len + 1) {
        ADD_FAILURE() << "no room for the fall at column " << i0;
        return HybridReach(f);
    }
    const int lipM = (int)std::ceil(f.levelUm[(size_t)jb * f.nx + i0] * 1e-6) + 6;
    auto flume = [&](int i, int j) {
        return j >= jb - len && j < jb && i < i0 + 4 && (i >= i0 || (i >= i0 - west && j < jb - len + 4));
    };
    for (int j = jb - len - 1; j < jb; ++j)
        for (int i = i0 - west - 1; i <= i0 + 4; ++i) {
            const size_t k = (size_t)j * f.nx + i;
            if (flume(i, j)) {
                g.bedUm[k] = lipM * 1000000;
                g.levelUm[k] = lipM * 1000000 + 700000;
                continue;
            }
            bool wall = false;
            for (int b = -1; b <= 1; ++b)
                for (int a = -1; a <= 1; ++a) wall = wall || flume(i + a, j + b);
            if (wall) { g.bedUm[k] = (lipM + 3) * 1000000; g.levelUm[k] = ReachField::kDryLevel; }
        }
    HybridBenchScene s = HybridReach(g);
    s.name = "fall";
    for (int j = jb - len; j < jb - len + 4; ++j) s.h->setSourceMm3s(i0 - west, j, 2000000000ll);
    return s;
}

// What runs in 3D: the wet columns inside boxes, and the wet cells that rest on nothing (falling water).
void Count3D(const Hybrid& h, int64_t* wetCols, int64_t* fallingCells) {
    *wetCols = 0; *fallingCells = 0;
    for (int j = 0; j < h.g.ny(); ++j)
        for (int i = 0; i < h.g.nx(); ++i)
            if (h.boxAt(i, j) >= 0 && h.columnWaterUm(i, j) > 0) ++*wetCols;
    for (int b = 0; b < h.boxCount(); ++b) {
        const Cells& c = *h.cells(b);
        for (int k = 0; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i)
                    if (c.fillUm(i, j, k) > 0 && !c.supported(i, j, k)) ++*fallingCells;
    }
}

// A dug canal: 192 m long, 4 m wide, level bed 3 m under the ground, 2 m of water, 8 m^3/s through it.
HybridBenchScene HybridCanal() {
    const int nx = 192, ny = 24;
    std::vector<int> bed((size_t)nx * ny, 4);
    std::vector<int32_t> lvl((size_t)nx * ny, ReachField::kDryLevel);
    for (int j = 10; j < 14; ++j)
        for (int i = 0; i < nx; ++i) { bed[(size_t)j * nx + i] = 1; lvl[(size_t)j * nx + i] = 3000000; }
    HybridBenchScene s = MakeHybridScene("canal", nx, ny, bed, lvl, 1000);
    for (int j = 10; j < 14; ++j) s.h->setSourceMm3s(0, j, 2000000000ll);
    return s;
}

// MakeSceneB(2.0)'s basin, sill and channels, on the hybrid.
HybridBenchScene HybridReservoir() {
    const auto b = MakeSceneB(2.0);
    const int nx = b->nx(), ny = b->ny();
    std::vector<int> bed((size_t)nx * ny);
    std::vector<int32_t> lvl((size_t)nx * ny, 3000000);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) bed[(size_t)j * nx + i] = (int)(b->bedUm(i, j) / 1000000);
    HybridBenchScene s = MakeHybridScene("reservoir", nx, ny, bed, lvl, 1000);
    for (int j = 28; j < 32; ++j) s.h->setSourceMm3s(0, j, 500000000ll);
    return s;
}

double ThreadCpuMs() {
    timespec t{};
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    return t.tv_sec * 1e3 + t.tv_nsec * 1e-6;
}

TEST(SweReach, HybridThreeScenesHashesAndTiming) {
    auto env = [](const char* n, int d) { const char* v = std::getenv(n); return v && *v ? std::atoi(v) : d; };
    const int ticks = std::max(1, env("SWE_HYBRID_TICKS", 8)), warm = env("SWE_HYBRID_WARM", 200);
    const int reps = std::max(1, env("SWE_HYBRID_REPS", 1));
    ReachField f = AnalyticReach(320, 320);
    const char* file = std::getenv("SWE_REACH_FILE");
    if (file && *file) ASSERT_TRUE(LoadReachField(f, file)) << file;
    std::printf("[ swe hybrid ] reach field: %s; %d warm + %d timed ticks, %d repeat(s)\n",
                file && *file ? file : "AnalyticReach(320, 320)", warm, ticks, reps);
    const int kT[4] = { 1, 2, 4, 8 };
    constexpr int N = 4; // reach, canal, reservoir, fall
    // the sets whose ms/tick are added up: the gate's (with the fall as its reach), the 2D reach's, all four
    const char* kSet[3] = { "fall+canal+reservoir", "reach+canal+reservoir", "all four" };
    const bool in[3][N] = { { false, true, true, true }, { true, true, true, false }, { true, true, true, true } };
    uint64_t ref[N] = {};
    double best[3][4], bestCpu = 1e30; // bestCpu: the gate set on 1 thread
    for (auto& b : best) for (double& d : b) d = 1e30;
    for (int rep = 0; rep < reps; ++rep)
        for (int n = 0; n < 4; ++n) {
            std::unique_ptr<JobSystem> js = kT[n] > 1 ? std::make_unique<JobSystem>((unsigned)(kT[n] - 1)) : nullptr;
            HybridBenchScene s[N] = { HybridReach(f), HybridCanal(), HybridReservoir(), HybridFall(f) };
            for (auto& x : s) { x.h->setJobs(js.get()); x.h->evaluate(); }
            for (int t = 0; t < warm; ++t)
                for (auto& x : s) x.h->tick();
            std::vector<double> ms[3];
            for (auto& v : ms) v.assign(ticks, 0.0);
            double part[N] = {}, cpu[N] = {};
            int64_t wetMin[N], fallMin[N], wetSum[N] = {}, fallSum[N] = {};
            for (int k = 0; k < N; ++k) wetMin[k] = fallMin[k] = INT64_MAX;
            for (int t = 0; t < ticks; ++t)
                for (int k = 0; k < N; ++k) {
                    const double c0 = ThreadCpuMs();
                    const auto t0 = std::chrono::steady_clock::now();
                    s[k].h->tick();
                    const double d = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
                    cpu[k] += ThreadCpuMs() - c0;
                    part[k] += d;
                    for (int m = 0; m < 3; ++m) if (in[m][k]) ms[m][t] += d;
                    int64_t wet, falling; // outside the timing
                    Count3D(*s[k].h, &wet, &falling);
                    wetMin[k] = std::min(wetMin[k], wet); wetSum[k] += wet;
                    fallMin[k] = std::min(fallMin[k], falling); fallSum[k] += falling;
                }
            EXPECT_GT(wetMin[3], 0) << "the fall scene has a timed tick with no wet 3D column";
            EXPECT_GT(fallMin[3], 0) << "the fall scene has a timed tick with no falling 3D cell";
            for (int m = 0; m < 3; ++m) {
                double mean = 0;
                for (double d : ms[m]) mean += d / ticks;
                std::sort(ms[m].begin(), ms[m].end());
                best[m][n] = std::min(best[m][n], mean);
                std::printf("[ swe hybrid ] rep %d, %d thread(s), %s: %.3f ms/tick mean, median %.3f, p95 %.3f, worst %.3f\n",
                            rep, kT[n], kSet[m], mean, ms[m][ticks / 2], ms[m][(size_t)(ticks - 1) * 95 / 100], ms[m].back());
            }
            if (kT[n] == 1) bestCpu = std::min(bestCpu, (cpu[1] + cpu[2] + cpu[3]) / ticks);
            for (int k = 0; k < N; ++k) {
                Hybrid& h = *s[k].h;
                int64_t cells = 0;
                for (int b = 0; b < h.boxCount(); ++b) cells += (int64_t)h.cells(b)->nx() * h.cells(b)->ny() * h.cells(b)->nz();
                const uint64_t hash = h.stateHash();
                std::printf("[ swe hybrid ]   %-9s %.3f ms/tick (caller thread CPU %.3f); %dx%dx%d, 3D tiles %d of %d, boxes %d (%lld cells), "
                            "wet 3D columns min %lld mean %.1f, falling cells min %lld mean %.1f, mass error %lld um, rebuilds %d, hash %016llx\n",
                            s[k].name, part[k] / ticks, cpu[k] / ticks, h.g.nx(), h.g.ny(), s[k].nz, h.mask.count(Tier::D3),
                            h.mask.tileCount(), h.boxCount(), (long long)cells, (long long)wetMin[k], (double)wetSum[k] / ticks,
                            (long long)fallMin[k], (double)fallSum[k] / ticks, (long long)h.massErrorUm(), h.rebuilds(),
                            (unsigned long long)hash);
                EXPECT_EQ(h.massErrorUm(), 0) << s[k].name;
                EXPECT_EQ(h.worstLedgerUm(), 0) << s[k].name;
                if (rep == 0 && n == 0) ref[k] = hash;
                else EXPECT_EQ(hash, ref[k]) << s[k].name << ", " << kT[n] << " threads";
            }
            std::fflush(stdout);
        }
    for (int m = 0; m < 3; ++m)
        for (int n = 0; n < 4; ++n)
            std::printf("[ swe hybrid ] best of %d, %d thread(s), %s: %.3f ms/tick (gate 8 ms at -O3: %s)\n", reps, kT[n], kSet[m],
                        best[m][n], best[m][n] < 8.0 ? "under" : "OVER");
    std::printf("[ swe hybrid ] best of %d, 1 thread CPU, %s: %.3f ms/tick (gate 8 ms at -O3: %s)\n", reps, kSet[0], bestCpu,
                bestCpu < 8.0 ? "under" : "OVER");
}

} // namespace
#endif

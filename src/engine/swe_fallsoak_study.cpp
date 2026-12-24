// STUDY (not for merge, #4176): the S0 test spot's basin and fall rebuilt without the world: which 3D cells speed up first.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "swe_tier.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>
using namespace swe;
namespace {
struct Var { std::string name; int cflp = 400, dt = 25000, ten = 50; bool seamMom = true, share = false, fix = false; double q = 3.3258, level = 12.8, deep = 10.0; };
double BedM(double x, double y, const Var& v) {          // m over the box floor (611 m)
    if (x > 16.0) return 21.46 + 0.17 * std::fabs(y);
    const double r = std::hypot(x + 2.0, y), west = 9.1 + 0.08 * (x + 64.0) + 0.1 * std::max(0.0, std::fabs(y) - 4.0);
    const double cap = r >= 18.0 ? 12.8 + 0.5 * (r - 18.0) : 12.8 - v.deep * (1.0 - (r / 18.0) * (r / 18.0));
    return std::min(west, cap);
}
void RunVar(const Var& v, double minutes) {
    FILE* out = std::fopen(("/cache/soak4176/syn-" + v.name + ".txt").c_str(), "w");
    if (!out) return;
    std::setvbuf(out, nullptr, _IOLBF, 0);
    constexpr int n = 128;
    Terrain3 t(n, n, 32);
    std::vector<double> bed((size_t)n * n);
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const double b = BedM(i + 0.5 - 64, j + 0.5 - 64, v);
            bed[(size_t)j * n + i] = b;
            for (int k = 0; k < std::min(32, (int)b); ++k) t.set(i, j, k, true);
            if (v.share) t.setBedUm(i, j, (int64_t)(b * 1e6));
        }
    Config c2; c2.nx = c2.ny = n;
    c2.edge[West] = Edge::ManningOutflow; c2.edgeSlopeE6[West] = 20000;
    Config3 c3; c3.cflPressurePermille = v.cflp; c3.maxSubstepUs = v.dt; c3.tensionPermille = v.ten; c3.seamMomentum = v.seamMom; c3.fallFix = v.fix;
    Hybrid h(c2, c3, t, TierConfig{});
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            const double x = i + 0.5 - 64, y = j + 0.5 - 64;
            if (std::hypot(x + 2, y) < 18.0 && x < 16 && bed[(size_t)j * n + i] < v.level)
                h.setDepthUm(i, j, (int32_t)((v.level - bed[(size_t)j * n + i]) * 1e6));
            if (i == 126 && std::fabs(y) < 4) h.setSourceMm3s(i, j, (int64_t)(v.q * 1e9 / 8));
        }
    h.evaluate();
    int re = -1, crossed = 0; double worst = 0;
    for (int64_t s = 1; s <= (int64_t)(minutes * 2400); ++s) {
        h.tick();
        if (h.rebuilds() != re) {
            re = h.rebuilds();
            for (int b = 0; b < h.boxCount(); ++b) std::fprintf(out, "BOX t %.3f re %d b%d x%+d y%+d %d %d %d\n", s / 40.0, re, b, h.boxX(b) - 64, h.boxY(b) - 64, h.cells(b)->nx(), h.cells(b)->ny(), h.cells(b)->nz());
        }
        if (s % 4) continue;
        double fa = 0, fs = 0, ke = 0, kz = 0, over = 0, under = 0, gap = 0; int A[4] = {}, S[4] = {};
        for (int b = 0; b < h.boxCount(); ++b) {
            const Cells& q = *h.cells(b);
            for (int k = 0; k < q.nz(); ++k) for (int j = 0; j < q.ny(); ++j) for (int i = 0; i < q.nx(); ++i) {
                const double f = q.fillUm(i, j, k) * 1e-6;
                if (f < 0.01) continue;
                double w[3]; for (int a = 0; a < 3; ++a) w[a] = q.velE9(i, j, k, a) * 1e-9;
                const double sp = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
                if (sp > fa) { fa = sp; A[0] = b; A[1] = i; A[2] = j; A[3] = k; }
                if (k < 12 && !q.supported(i, j, k)) gap += f;       // unsupported water below the lake's level
                if (!q.supported(i, j, k)) continue;
                ke += 0.5 * f * sp * sp; kz += 0.5 * f * w[2] * w[2];
                if (sp > fs) { fs = sp; S[0] = b; S[1] = i; S[2] = j; S[3] = k; }
                if (k + 1 < q.nz() && q.fillUm(i, j, k + 1) > 0) { over = std::max(over, f - q.openUm(i, j, k) * 1e-6); under = std::min(under, f - q.openUm(i, j, k) * 1e-6); }
            }
        }
        const bool cross = h.boxCount() && fa > worst + 1.0 && fa > 5.0 && s > 1200 && crossed < 8;
        if (h.boxCount() && (s % 400 == 0 || cross))
            std::fprintf(out, "P t %.1f fast %.2f x%+d y%+d k%d f %d | sup %.2f x%+d y%+d k%d f %d | KE %.2f z %.2f over %.4f under %.4f air %.2f | cfl %lld vol3 %.2f 2D %.2f mass %lld\n", s / 40.0, fa,
                h.boxX(A[0]) + A[1] - 64, h.boxY(A[0]) + A[2] - 64, A[3], h.cells(A[0])->fillUm(A[1], A[2], A[3]), fs, h.boxX(S[0]) + S[1] - 64, h.boxY(S[0]) + S[2] - 64, S[3], h.cells(S[0])->fillUm(S[1], S[2], S[3]),
                ke, kz, over, under, gap, (long long)h.cells(0)->cflLimitUs(), h.cells(0)->totalUm() * 1e-6, h.g.totalUm() * 1e-6, (long long)h.massErrorUm());
        if (cross || (s % 2400 == 0 && h.boxCount())) {
            if (cross) { ++crossed; worst = fa; }
            const Cells& q = *h.cells(cross ? A[0] : 0);
            const int bi = cross ? A[0] : 0, ci = cross ? A[1] : 62 - h.boxX(0), cj = cross ? A[2] : 64 - h.boxY(0);
            for (int d = 0; d < 5; ++d) {
                const int i = ci + (d == 1) - (d == 2), j = cj + (d == 3) - (d == 4);
                if (i < 0 || j < 0 || i >= q.nx() || j >= q.ny()) continue;
                for (int k = q.nz() - 1; k >= 0; --k)
                    if (q.fillUm(i, j, k) > 0)
                        std::fprintf(out, "  C%d x%+d y%+d k%d f %d sup %d H %.3f v %.3f %.3f %.3f\n", d, h.boxX(bi) + i - 64, h.boxY(bi) + j - 64, k, q.fillUm(i, j, k), (int)q.supported(i, j, k), q.headUm(i, j, k) * 1e-6,
                            q.velE9(i, j, k, 0) * 1e-9, q.velE9(i, j, k, 1) * 1e-9, q.velE9(i, j, k, 2) * 1e-9);
                if (!cross) break;
            }
        }
    }
    std::fprintf(out, "END\n");
    std::fclose(out);
}
} // namespace
TEST(SweFallSoak, DISABLED_Study) {
    const double m = std::getenv("SOAK_MIN") ? std::atof(std::getenv("SOAK_MIN")) : 7.0;
    std::vector<Var> vs(3);
    vs[0].name = "fix"; vs[0].fix = true;
    vs[1].name = "fix-q8"; vs[1].fix = true; vs[1].q = 8;
    vs[2].name = "q8"; vs[2].q = 8;
    std::vector<std::thread> th;
    for (const Var& v : vs) th.emplace_back([&v, m] { RunVar(v, m); });
    for (auto& x : th) x.join();
}
// A 10 m lake, its west half a 3D box, the river into the 2D half, out over a sill in the west: the seam is in mid-lake.
TEST(SweFallSoak, DISABLED_MidLake) {
    struct M { const char* name; bool fix, noShear, mom; double q; };
    const std::vector<M> ms = { { "base", false, false, true, 0.42 }, { "fallfix", true, false, true, 0.42 }, { "noshear", false, true, true, 0.42 },
                                { "nomom", false, false, false, 0.42 }, { "base-q1", false, false, true, 1.0 }, { "noshear-q1", false, true, true, 1.0 } };
    std::vector<std::thread> th;
    for (const M& m : ms) th.emplace_back([m] {
        FILE* out = std::fopen((std::string("/cache/soak4176/mid-") + m.name + ".txt").c_str(), "w");
        if (!out) return;
        std::setvbuf(out, nullptr, _IOLBF, 0);
        Config c2; c2.nx = 40; c2.ny = 8;
        c2.edge[West] = Edge::ManningOutflow; c2.edgeSlopeE6[West] = 20000;
        Config3 c3; c3.nx = 20; c3.ny = 8; c3.nz = 14; c3.fallFix = m.fix; c3.noShear = m.noShear; c3.seamMomentum = m.mom;
        Grid g(c2); Cells c(c3); Coupled s(g, c, 4, 0);
        for (int j = 0; j < 8; ++j) {
            for (int i = 0; i < 40; ++i) {
                const bool box = i >= 4 && i < 24;
                g.setBedUm(i, j, box ? kBlockedBedUm : i < 8 ? 10000000 : 0);
                if (!box && i >= 24) g.setDepthUm(i, j, 10200000);
            }
            for (int i = 0; i < 20; ++i)
                for (int k = 0; k < 14; ++k) {
                    if (i < 4 && k < 10) c.setSolid(i, j, k, true);
                    else if (k < 10) c.setFillUm(i, j, k, c.capUm());
                    else if (k == 10) c.setFillUm(i, j, k, 200000);
                }
            g.setSourceMm3s(38, j, (int64_t)(m.q * 1e9));
        }
        s.autoPorts(true, false);
        for (int t = 1; t <= 600 * 40; ++t) {
            s.step(25000);
            if (t % 800) continue;
            double fast = 0, ke = 0; int F[3] = {};
            for (int k = 0; k < 14; ++k) for (int j = 0; j < 8; ++j) for (int i = 0; i < 20; ++i) {
                const double f = c.fillUm(i, j, k) * 1e-6; if (f < 0.01) continue;
                double v2 = 0; for (int a = 0; a < 3; ++a) { const double v = c.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                ke += 0.5 * f * v2; if (v2 > fast * fast) { fast = std::sqrt(v2); F[0] = i; F[1] = j; F[2] = k; }
            }
            std::fprintf(out, "M t %d fast %.2f at %d %d %d KE %.2f | seam top v %.3f f %d 2D depth %.4f | mass %lld seam %lld\n", t / 40, fast, F[0], F[1], F[2], ke, c.velE9(19, 4, 10, 0) * 1e-9, c.fillUm(19, 4, 10),
                g.depthUm(24, 4) * 1e-6, (long long)s.massErrorUm(), (long long)s.seamErrorUm());
        }
        std::fclose(out);
    });
    for (auto& x : th) x.join();
}

// #6010: a 10 m lake, its west half a 3D box, out through a narrow gap in the west: the surface current crosses the seam.
TEST(SweFallSoak, DISABLED_NarrowOut) {
    struct M { const char* name; int ny, gap, lake2; double q; };
    const std::vector<M> ms = { { "a", 8, 2, 16, 3.3 }, { "b", 16, 2, 16, 3.3 }, { "c", 16, 4, 16, 6.0 }, { "d", 24, 4, 24, 3.3 }, { "e", 4, 2, 10, 1.6 }, { "f", 8, 4, 16, 6.0 } };
    const char* tag = std::getenv("P_BOUND") ? std::getenv("P_BOUND") : "0";
    std::vector<std::thread> th;
    for (const M& m : ms) th.emplace_back([m, tag] {
        FILE* out = std::fopen((std::string("/cache/p6010/gap-") + tag + "-" + m.name + ".txt").c_str(), "w");
        if (!out) return;
        std::setvbuf(out, nullptr, _IOLBF, 0);
        const int bx = 20, nx2 = 4 + bx + m.lake2, g0 = (m.ny - m.gap) / 2;
        Config c2; c2.nx = nx2; c2.ny = m.ny;
        c2.edge[West] = Edge::ManningOutflow; c2.edgeSlopeE6[West] = 20000;
        Config3 c3; c3.nx = bx; c3.ny = m.ny; c3.nz = 14;
        Grid g(c2); Cells c(c3); Coupled s(g, c, 4, 0);
        for (int j = 0; j < m.ny; ++j) {
            const bool gap = j >= g0 && j < g0 + m.gap;
            for (int i = 0; i < nx2; ++i) {
                const bool box = i >= 4 && i < 4 + bx;
                g.setBedUm(i, j, box ? kBlockedBedUm : i < 4 ? (gap ? 10000000 : 14000000) : 0);
                if (i >= 4 + bx) g.setDepthUm(i, j, 10300000);
            }
            for (int i = 0; i < bx; ++i)
                for (int k = 0; k < 14; ++k) {
                    if (i < 4 && (k < 10 || !gap)) c.setSolid(i, j, k, true);
                    else if (k < 10) c.setFillUm(i, j, k, c.capUm());
                    else if (k == 10) c.setFillUm(i, j, k, 300000);
                }
            g.setSourceMm3s(nx2 - 2, j, (int64_t)(m.q / m.ny * 1e9));
        }
        s.autoPorts(true, false);
        for (int t = 1; t <= 480 * 40; ++t) {
            s.step(25000);
            if (t % 800) continue;
            double fast = 0; int F = 0, fill = 0;
            for (int j = 0; j < m.ny; ++j) { const double v = std::fabs(c.velE9(bx - 1, j, 10, 0)) * 1e-9; if (c.fillUm(bx - 1, j, 10) > 10000 && v > fast) { fast = v; F = j; fill = c.fillUm(bx - 1, j, 10); } }
            std::fprintf(out, "N t %d seam top fast %.3f j%d f %d below %.3f | 2D eta %.4f | mass %lld\n", t / 40, fast, F, fill, c.velE9(bx - 1, F, 9, 0) * 1e-9, g.surfaceUm(4 + bx, F) * 1e-6, (long long)s.massErrorUm());
        }
        std::fclose(out);
    });
    for (auto& x : th) x.join();
}
#endif

// (#4176) How fast S0's water front runs after a dam or a plug is dug away, against an independent shallow-water solver
// written here (HLL, floats, fine cells, n = 0.03; no S0 code), with the same opening at the same time. Arrival times are read
// on S0's 1 m columns in both.
#ifdef RAYLIBGAME_UNIT_TESTS
#include "s0sites.h"
#include "s0spot.h"
#include "s0terrain.h"
#include "s0world.h"
#include "swe_tier.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "world.h"

#include <gtest/gtest.h>
#include <raymath.h>

#include <cmath>
#include <cstdio>
#include <functional>
#include <vector>

namespace {

constexpr int kN = 128, kOrigin = 192;           // columns a side; the window's first region column
constexpr int kGate = 52, kX0 = 4, kX1 = 120;    // the plug's column; the open columns [kX0, kX1)
constexpr int kMidJ = 64;
constexpr double kTick = 0.025;
// what the study changes: the depth behind the plug and Manning's n (E4) everywhere
struct Params { double depth = 4.0; int nE4 = 300; } gSet;
constexpr int64_t kM = 1000000;
constexpr int kTicks = 240;                      // 6 s

// The open columns of a scene (the rest is rock over the water); the plug is the open part of column kGate.
using Shape = std::function<bool(int i, int j)>;
bool InX(int i) { return i >= kX0 && i < kX1; }
bool Dam(int i, int j) { return InX(i) && j >= 56 && j < 72; }                             // the whole 16 m width
bool Lake(int i, int j) { return i >= kX0 && i < kGate && j >= 40 && j < 88; }
bool Trench(int i, int j) { return Lake(i, j) || (InX(i) && i >= kGate && j >= 63 && j < 66); } // 3 m wide, out of a lake
bool Gap(int i, int j) {                                                                    // 5 m wide, onto a plain
    return Lake(i, j) || (i == kGate && j >= 62 && j < 67) || (InX(i) && i > kGate && j >= 40 && j < 88);
}

// depth of the columns beyond the plug along the middle row, per tick (0: before the first)
struct Trace { std::vector<std::vector<double>> h; };

// First time the column d (0: the first past the plug) is deeper than thr, between ticks by a straight line; -1: never.
double ColumnTime(const Trace& t, int d, double thr) {
    for (size_t n = 1; n < t.h.size(); ++n) {
        const double a = t.h[n - 1][(size_t)d], b = t.h[n][(size_t)d];
        if (b > thr) return kTick * ((double)n - 1 + (thr - a) / (b - a));
    }
    return -1;
}
double Arrival(const Trace& t, int metres, double thr) {
    const double a = ColumnTime(t, metres - 1, thr), b = ColumnTime(t, metres, thr);
    return a < 0 || b < 0 ? -1 : 0.5 * (a + b);
}
int FrontM(const std::vector<double>& h, double thr) {
    int d = 0;
    while (d < (int)h.size() && h[(size_t)d] > thr) ++d;
    return d;
}

// ---- The reference: 2D shallow water on a flat bed, first-order HLL with an upwind transverse momentum ----
struct Ref {
    int nx, ny, per; // per: cells a metre
    double dx;
    std::vector<double> h, u, v;
    std::vector<uint8_t> open;
    // oneRow: the shape is the same along j, one row of cells stands for it
    Ref(const Shape& s, int per_, bool oneRow) : nx(kN * per_), ny(oneRow ? 1 : kN * per_), per(per_), dx(1.0 / per_) {
        h.assign((size_t)nx * ny, 0); u = v = h;
        open.assign(h.size(), 0);
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                open[(size_t)j * nx + i] = s(i / per, oneRow ? kMidJ : j / per);
                if (open[(size_t)j * nx + i] && i / per < kGate) h[(size_t)j * nx + i] = gSet.depth;
            }
    }
    struct F { double m, n, t; }; // mass, momentum along the face's normal, across it
    static F Hll(double hl, double ul, double tl, double hr, double ur, double tr) {
        constexpr double g = 9.81;
        if (hl <= 0 && hr <= 0) return { 0, 0, 0 };
        const double cl = std::sqrt(g * hl), cr = std::sqrt(g * hr);
        double sl, sr;
        if (hl <= 0) { sl = ur - 2 * cr; sr = ur + cr; }
        else if (hr <= 0) { sl = ul - cl; sr = ul + 2 * cl; }
        else { sl = std::min(ul - cl, ur - cr); sr = std::max(ul + cl, ur + cr); }
        const double ml = hl * ul, mr = hr * ur, nl = ml * ul + 0.5 * g * hl * hl, nr = mr * ur + 0.5 * g * hr * hr;
        F f;
        if (sl >= 0) { f.m = ml; f.n = nl; }
        else if (sr <= 0) { f.m = mr; f.n = nr; }
        else {
            f.m = (sr * ml - sl * mr + sl * sr * (hr - hl)) / (sr - sl);
            f.n = (sr * nl - sl * nr + sl * sr * (mr - ml)) / (sr - sl);
        }
        f.t = f.m * (f.m > 0 ? tl : tr);
        return f;
    }
    void advance(double T) {
        while (T > 1e-12) {
            double s = 1e-9;
            for (size_t q = 0; q < h.size(); ++q)
                if (h[q] > 0) s = std::max(s, std::max(std::abs(u[q]), std::abs(v[q])) + 2 * std::sqrt(9.81 * h[q]));
            const double dt = std::min(T, (ny > 1 ? 0.4 : 0.8) * dx / s), k = dt / dx;
            std::vector<double> dh(h.size(), 0), dn(h.size(), 0), dt2(h.size(), 0);
            auto face = [&](size_t a, bool la, size_t b, bool lb, bool x) { // a before b; a closed side mirrors the other
                if (!la && !lb) return;
                std::vector<double>&N = x ? u : v, &C = x ? v : u, &DN = x ? dn : dt2, &DC = x ? dt2 : dn;
                const F f = Hll(la ? h[a] : h[b], la ? N[a] : -N[b], la ? C[a] : C[b], lb ? h[b] : h[a], lb ? N[b] : -N[a], lb ? C[b] : C[a]);
                if (la) { dh[a] -= k * f.m; DN[a] -= k * f.n; DC[a] -= k * f.t; }
                if (lb) { dh[b] += k * f.m; DN[b] += k * f.n; DC[b] += k * f.t; }
            };
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i + 1 < nx; ++i) {
                    const size_t q = (size_t)j * nx + i;
                    if (h[q] > 0 || h[q + 1] > 0) face(q, open[q], q + 1, open[q + 1], true);
                }
            for (int j = 0; j + 1 < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    const size_t q = (size_t)j * nx + i;
                    if (h[q] > 0 || h[q + nx] > 0) face(q, open[q], q + nx, open[q + nx], false);
                }
            for (size_t q = 0; q < h.size(); ++q) {
                if (!open[q]) continue;
                const double hu = h[q] * u[q] + dn[q], hv = h[q] * v[q] + dt2[q];
                h[q] = std::max(0.0, h[q] + dh[q]);
                if (h[q] < 1e-6) { u[q] = v[q] = 0; continue; }
                u[q] = hu / h[q]; v[q] = hv / h[q];
                // Manning over the step, implicit: w = w0 / (1 + a w) with a = g n^2 dt / h^(4/3)
                const double w0 = std::hypot(u[q], v[q]), n = gSet.nE4 * 1e-4;
                const double a = 9.81 * n * n * dt / std::pow(h[q], 4.0 / 3.0);
                const double f = 2 / (1 + std::sqrt(1 + 4 * a * w0));
                u[q] *= f; v[q] *= f;
            }
            T -= dt;
        }
    }
    std::vector<double> row() const { // over 1 m columns
        std::vector<double> r;
        const int j0 = ny == 1 ? 0 : kMidJ * per, nj = ny == 1 ? 1 : per;
        for (int c = kGate + 1; c < kX1; ++c) {
            double sum = 0;
            for (int j = j0; j < j0 + nj; ++j)
                for (int i = c * per; i < (c + 1) * per; ++i) sum += h[(size_t)j * nx + i];
            r.push_back(sum / (per * nj));
        }
        return r;
    }
};
Trace RunRef(const Shape& s, int per, bool oneRow) {
    Ref r(s, per, oneRow);
    Trace t;
    t.h.push_back(r.row());
    for (int n = 0; n < kTicks; ++n) { r.advance(kTick); t.h.push_back(r.row()); }
    return t;
}

// ---- S0: lake bed, trench and plain at 2 m, rock to 10 m ----
int64_t BedUm(const Shape& s, int i, int j) { return s(i, j) && i != kGate ? 2 * kM : 10 * kM; }
std::vector<swe::ColumnRock> Opening(const Shape& s, int origin) {
    std::vector<swe::ColumnRock> cols;
    for (int j = 0; j < kN; ++j)
        if (s(kGate, j)) cols.push_back({ kGate + origin, j + origin, { { 0, 2 * kM } } });
    return cols;
}
struct Break { Trace t; int boxAt = -1, ticksInBox = 0; int64_t massErr = 0; };
Break Watch(const std::function<const swe::Hybrid&()>& water, const std::function<void()>& open, const std::function<void()>& tick) {
    for (int n = 0; n < 40; ++n) tick(); // 1 s behind the plug
    open();
    Break r;
    auto row = [&] {
        std::vector<double> h;
        for (int c = kGate + 1; c < kX1; ++c) h.push_back((double)water().columnWaterUm(c, kMidJ) * 1e-6);
        return h;
    };
    r.t.h.push_back(row());
    for (int n = 0; n < kTicks; ++n) {
        tick();
        r.t.h.push_back(row());
        if (water().boxAt(kGate, kMidJ) >= 0) { ++r.ticksInBox; if (r.boxAt < 0) r.boxAt = n + 1; }
    }
    r.massErr = water().massErrorUm();
    return r;
}
Break RunHybrid(const Shape& s, const swe::TierConfig& tier, bool seamKeepsHead) {
    swe::Config c2;
    c2.nx = c2.ny = kN;
    c2.tileSize = 16;
    c2.seamKeepsHead = seamKeepsHead;
    swe::Terrain3 rock(kN, kN, 16);
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) rock.setBedUm(i, j, BedUm(s, i, j));
    c2.manningE4 = gSet.nE4;
    swe::Config3 c3;
    c3.manningE4 = gSet.nE4;
    swe::Hybrid h(c2, c3, rock, tier);
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kGate; ++i) if (s(i, j)) h.setDepthUm(i, j, (int32_t)(gSet.depth * 1e6));
    h.evaluate();
    return Watch([&]() -> const swe::Hybrid& { return h; }, [&] { h.setColumns(Opening(s, 0)); }, [&] { h.tick(); });
}
s0spot::Inputs SpotInputs(const Shape& s) {
    s0spot::Inputs in;
    in.radius = in.floorRadius = 60000.0f;
    in.east = { 1, 0, 0 }; in.north = { 0, 0, -1 }; in.up = { 0, 1, 0 };
    in.rock = swe::Terrain3(kN, kN, 16);
    in.lakeUm.assign(kN * kN, 0);
    in.sourceMm3s.assign(kN * kN, 0);
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) {
            in.bedUm.push_back(BedUm(s, i, j));
            if (i < kGate && s(i, j)) in.lakeUm[(size_t)j * kN + i] = (int32_t)(gSet.depth * 1e6);
            for (int k = 0; k < (int)(in.bedUm.back() / kM); ++k) in.rock.set(i, j, k, true);
        }
    return in;
}
Break RunSpot(const Shape& s) {
    s0spot::Spot spot(SpotInputs(s));
    return Watch([&]() -> const swe::Hybrid& { return spot.water(); },
                 [&] { spot.SetColumns(swe::RockOf::Ground, Opening(s, 0)); }, [&] { spot.Tick(); });
}
struct FnSource : s0sites::ColumnSource {
    Shape s;
    explicit FnSource(Shape f) : s(std::move(f)) {}
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kOrigin, y = cy * s0sites::kChunk + j - kOrigin;
                s0sites::Column& c = out[j * s0sites::kChunk + i];
                c = s0sites::Column{};
                c.bedUm = BedUm(s, x, y);
                c.depthUm = x < kGate && s(x, y) ? (int32_t)(gSet.depth * 1e6) : 0;
            }
    }
};
Break RunWindow(const Shape& s) { // the walking window
    s0sites::Config c;
    c.regionNx = c.regionNy = 512;
    c.layers = 16;
    c.window = kN;
    c.settleMaxTicks = 0;
    s0sites::Site site(c, std::make_shared<FnSource>(s));
    site.update(256, 256);
    EXPECT_EQ(site.originX(), kOrigin);
    EXPECT_EQ(site.originY(), kOrigin);
    return Watch([&]() -> const swe::Hybrid& { return *site.window(); },
                 [&] { site.setColumns(swe::RockOf::Ground, Opening(s, kOrigin)); }, [&] { site.tick(); });
}

struct Row { const char* name; Trace t; };
constexpr int kAt[3] = { 5, 10, 20 }; // metres past the plug

// How much later than the reference the front runs from 5 to 20 m, as a part of the reference's time there. The start is
// not in it: 3D cells let the water fall before it runs, the reference pushes it off with the whole head at once.
double StretchLag(const Trace& ref, const Trace& t, double thr) {
    const double r5 = Arrival(ref, 5, thr), r20 = Arrival(ref, 20, thr), a5 = Arrival(t, 5, thr), a20 = Arrival(t, 20, thr);
    return r5 < 0 || r20 < 0 || a5 < 0 || a20 < 0 ? 1e9 : (a20 - a5) / (r20 - r5) - 1;
}
void Print(const char* scene, const Trace& ref, const std::vector<Row>& rows, double thr) {
    std::printf("[ s0front ] %s, arrival (s) of %.0f cm at 5, 10, 20 m: reference", scene, thr * 100);
    for (int d : kAt) std::printf(" %.3f", Arrival(ref, d, thr));
    std::printf("\n");
    for (const Row& r : rows) {
        std::printf("[ s0front ] %s,   %-14s", scene, r.name);
        for (int d : kAt) std::printf(" %.3f (%+.1f%%)", Arrival(r.t, d, thr), 100 * (Arrival(r.t, d, thr) / Arrival(ref, d, thr) - 1));
        std::printf("  5 to 20 m %+.1f%%\n", 100 * StretchLag(ref, r.t, thr));
    }
}
void Near(const char* scene, const Trace& ref, const Row& r, double thr) {
    for (int d : kAt) {
        const double want = Arrival(ref, d, thr), got = Arrival(r.t, d, thr);
        ASSERT_GT(want, 0);
        EXPECT_LT(std::abs(got - want) / want, 0.10) << scene << ", " << r.name << ", " << d << " m, " << thr;
    }
}
struct Runs { Trace ref; std::vector<Row> rows; }; // rows: 2D only, the spot, the window
Runs RunAll(const Shape& s, bool oneRow) {
    Runs a;
    a.ref = RunRef(s, oneRow ? 20 : 4, oneRow);
    swe::TierConfig flat = s0sites::Config().tier;
    flat.maxCells3 = 1; // no room for a box
    const Break two = RunHybrid(s, flat, true), spot = RunSpot(s), window = RunWindow(s);
    EXPECT_EQ(two.boxAt, -1);
    EXPECT_GT(spot.ticksInBox, 0) << "the opening is in a 3D box";
    EXPECT_GT(window.ticksInBox, 0);
    for (const Break* b : { &two, &spot, &window }) EXPECT_EQ(b->massErr, 0);
    a.rows = { { "2D only", two.t }, { "spot", spot.t }, { "window", window.t } };
    return a;
}
// The marks, at 10 cm of water: 2D within 10% at each distance; a 3D box loses at most 10% from 5 to 20 m.
void Gate(const char* scene, const Shape& s, bool oneRow, bool two, bool box) {
    const Runs a = RunAll(s, oneRow);
    for (double thr : { 0.01, 0.1 }) Print(scene, a.ref, a.rows, thr);
    if (two) Near(scene, a.ref, a.rows[0], 0.1);
    for (size_t q = 1; box && q < a.rows.size(); ++q)
        EXPECT_LT(StretchLag(a.ref, a.rows[q].t, 0.1), 0.10) << scene << ", " << a.rows[q].name;
}
// Everything within 10% everywhere, the thin tip (1 cm) too
void Strict(const char* scene, const Shape& s, bool oneRow) {
    const Runs a = RunAll(s, oneRow);
    for (double thr : { 0.01, 0.1 }) {
        Print(scene, a.ref, a.rows, thr);
        for (const Row& r : a.rows) Near(scene, a.ref, r, thr);
    }
}

} // namespace

TEST(S0Front, DamAcrossAChannel) { Gate("dam", Dam, true, true, true); }
TEST(S0Front, TrenchOutOfALakeIn2D) { Gate("trench", Trench, false, true, false); }

// Known failures (#4176); each is turned on by its fix.
// 1. The front in a 3 m trench takes 20% longer from 5 to 20 m in a box than in the reference. Cause: the mix of full cells
//    side by side (Cells::passLimit, 1/16 of the velocity difference a substep: 5 m^2/s at 12.5 ms). With the slabs' biharmonic
//    mix there it is 2.5%, but the lake over a dug chamber (SweColumns.AChamberUnderALake) then never comes to rest, up to the
//    40 m/s cap: that mix also holds an instability down, which has to go first.
TEST(S0Front, DISABLED_TrenchOutOfALakeInABox) { Gate("trench", Trench, false, false, true); }
// 2. In a box 10 cm of water is late at 5 and 10 m (a lag from the first metres), and on the 2D grid the 1 cm tip is early. Which of
//    box and reference is right at the start is open: do not tune to these.
TEST(S0Front, DISABLED_DamWithinTenPercentEverywhere) { Strict("dam", Dam, true); }
TEST(S0Front, DISABLED_TrenchWithinTenPercentEverywhere) { Strict("trench", Trench, false); }
TEST(S0Front, DISABLED_GapWithinTenPercentEverywhere) { Strict("gap", Gap, false); }

// By hand; printed, no gate: the lag by width, friction and cell size, for 3D cells alone (one box over everything, no 2D grid) and
// for the tier's box. Also the 1 cm tip's mean speed from t = sqrt(H / g) to 10 m, over sqrt(g H), to set beside dam-break
// experiments: 1.48 and 1.69 (Martin and Moyce 1952), 1.14 to 1.74 over ten runs, all as table 1 of Lobovsky et al. 2013
// (arXiv:1308.0115) gives them. Smooth beds, and a tip read from video, so a range and not a mark.
namespace {
Shape Wide(int w) {
    return [w](int i, int j) { return Lake(i, j) || (InX(i) && i >= kGate && j >= 64 - w / 2 && j < 64 - w / 2 + w); };
}
Trace RunCells(const Shape& s, int r) { // r cells a metre
    const int j0 = 38;
    swe::Config3 c3;
    c3.nx = 124 * r; c3.ny = 52 * r; c3.nz = 6 * r;
    c3.cellMm = 1000 / r;
    c3.manningE4 = gSet.nE4;
    swe::Cells c(c3);
    auto each = [&](const std::function<void(int, int, int, int, int)>& f) {
        for (int k = 0; k < c3.nz; ++k)
            for (int j = 0; j < c3.ny; ++j)
                for (int i = 0; i < c3.nx; ++i) f(i, j, k, i / r, j0 + j / r);
    };
    each([&](int i, int j, int k, int x, int y) {
        if (!s(x, y) || x == kGate) c.setSolid(i, j, k, true);
        else if (x < kGate && k + 1 <= gSet.depth * r) c.setFillUm(i, j, k, c.capUm());
    });
    for (int n = 0; n < 40; ++n) c.step(25000);
    each([&](int i, int j, int k, int x, int y) { if (x == kGate && s(x, y)) c.setSolid(i, j, k, false); });
    Trace t;
    for (int n = 0;; ++n) {
        std::vector<double> h;
        for (int x = kGate + 1; x < kX1; ++x) {
            double sum = 0;
            for (int k = 0; k < c3.nz; ++k)
                for (int q = 0; q < r * r; ++q) sum += c.fillUm(x * r + q % r, (kMidJ - j0) * r + q / r, k) * 1e-6;
            h.push_back(sum / (r * r));
        }
        t.h.push_back(h);
        if (n == kTicks) break;
        c.step(25000);
    }
    EXPECT_EQ(c.massErrorUm(), 0);
    return t;
}
double TipSpeed(const Trace& t) { // see above
    const double t1 = std::sqrt(gSet.depth / 9.81), at = t1 / kTick;
    const size_t n = (size_t)at;
    // the front at t1 between columns, from the arrival times on both sides of it
    int d = std::max(1, FrontM(t.h[n], 0.01));
    while (d > 1 && Arrival(t, d, 0.01) > t1) --d;
    while (d < 9 && Arrival(t, d + 1, 0.01) < t1) ++d;
    const double a = Arrival(t, d, 0.01), b = Arrival(t, d + 1, 0.01), x1 = d + (t1 - a) / (b - a);
    return (10 - x1) / (Arrival(t, 10, 0.01) - t1) / std::sqrt(9.81 * gSet.depth);
}
} // namespace

TEST(S0Front, DISABLED_LagStudy) {
    for (int n : { 0, 300 })
        for (int w : { 0, 3, 6, 12 }) { // 0: the dam
            gSet = { 4.0, n };
            const Shape s = w ? Wide(w) : Shape(Dam);
            const Trace ref = RunRef(s, w ? 4 : 20, w == 0);
            swe::TierConfig flat = s0sites::Config().tier, tier = flat;
            flat.maxCells3 = 1;
            const std::vector<Row> rows = { { "2D only", RunHybrid(s, flat, true).t }, { "tier's box", RunHybrid(s, tier, true).t },
                                            { "cells 1 m", RunCells(s, 1) }, { "cells 0.5 m", RunCells(s, 2) } };
            char name[64];
            std::snprintf(name, sizeof name, "study, %s %d m, n %.2f", w ? "trench" : "dam", w ? w : 16, n * 1e-4);
            Print(name, ref, rows, 0.1);
            std::printf("[ s0front ] %s, tip speed / sqrt(g H): reference %.2f", name, TipSpeed(ref));
            for (const Row& r : rows) std::printf(", %s %.2f", r.name, TipSpeed(r.t));
            std::printf("\n");
        }
    gSet = {};
}

// ---- The other delay: ticks from a terrain stroke until the water's rock has changed ----
namespace {
constexpr float kPlanet = 16000.0f;
struct Body {
    Planetoid p{ "s0f", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kPlanet };
    std::shared_ptr<const PlanetField> field = std::make_shared<PlanetField>(42u, kPlanet, false);
    float ground = field->elevation({ 0, 1, 0 }, 0.0f);
    float floorM = std::floor(ground) - 20.0f;
    Body() { p.field = field; }
    TerrainEdit dig(float radius) {
        TerrainEdit e{ { 0, kPlanet + ground, 0 }, radius, 0.0f };
        e.carve = true;
        TerrainDeltasBuilder b(p.edits ? *p.edits : TerrainDeltas{});
        b.apply(e, *field);
        p.edits = b.finish();
        return e;
    }
};
struct GroundSource : s0sites::ColumnSource {
    std::shared_ptr<const PlanetField> field;
    s0terrain::Rect rect;
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        s0terrain::Rect r = rect;
        r.i0 = cx * s0sites::kChunk - 256;
        r.j0 = cy * s0sites::kChunk - 256;
        s0terrain::Table t;
        std::string why;
        ASSERT_TRUE(s0terrain::SampleGround(*field, nullptr, r, t, &why, nullptr, 1)) << why;
        for (int q = 0; q < s0sites::kChunk * s0sites::kChunk; ++q) { out[q] = s0sites::Column{}; out[q].bedUm = t.bedUm[(size_t)q]; }
    }
};
} // namespace

TEST(S0Front, TicksFromAStrokeUntilTheGroundOpens) {
    for (float radius : { 2.0f, 4.0f, 6.0f }) {
        int spotFirst = -1, spotLast = -1, winFirst = -1, winLast = -1;
        {
            Body b;
            s0spot::Inputs in;
            in.radius = kPlanet; in.floorRadius = kPlanet + b.floorM;
            in.east = { 1, 0, 0 }; in.north = { 0, 0, -1 }; in.up = { 0, 1, 0 };
            in.rock = swe::Terrain3(48, 48, 40);
            in.bedUm.assign(48 * 48, 20 * kM);
            in.lakeUm.assign(48 * 48, 0);
            in.sourceMm3s.assign(48 * 48, 0);
            auto own = std::make_unique<s0spot::Spot>(std::move(in));
            s0spot::Spot& spot = *own;
            s0spot::Install(std::move(own), b.p.id);
            const TerrainEdit e = b.dig(radius);
            s0spot::TerrainEdited(b.p, &e, 1);
            for (int n = 1; n <= 400 && (n == 1 || s0spot::WaitingColumns() > 0); ++n) {
                if (s0spot::SendEditedColumns(b.p).changed > 0) { if (spotFirst < 0) spotFirst = n; spotLast = n; }
                spot.Tick(); // the send counts the water's ticks (kEditTicks)
            }
            s0spot::Reset();
        }
        {
            Body b;
            auto src = std::make_shared<GroundSource>();
            src->field = b.field;
            const s0world::Anchor an = s0world::AnchorAt({ 0, 1, 0 }, kPlanet);
            src->rect.frame = { an.up, an.east, an.north };
            src->rect.nx = src->rect.ny = s0sites::kChunk;
            src->rect.floorM = b.floorM;
            src->rect.nz = 40;
            s0world::World w([&](const Planetoid&, const s0world::Anchor&) -> s0world::Job {
                return [&](s0world::Region& r, std::string&) {
                    r.source = src;
                    r.cfg.regionNx = r.cfg.regionNy = 512;
                    r.cfg.layers = 40;
                    r.cfg.window = 64;
                    r.cfg.moveAt = 16;
                    r.floorRadius = kPlanet + b.floorM;
                    return true;
                };
            });
            const Vector3 at{ 0, kPlanet + b.ground + 2, 0 };
            w.Step(b.p, at, 0.0); w.Wait();
            w.Step(b.p, at, kTick); w.Wait();
            ASSERT_NE(w.view().now, nullptr);
            auto beds = [&] { std::vector<float> v; for (const auto& c : w.view().now->col) v.push_back(c.bedM); return v; };
            std::vector<float> was = beds();
            const TerrainEdit e = b.dig(radius);
            w.TerrainEdited(b.p, e.center, e.radius);
            for (int n = 1; n <= 400 && w.waitingBlocks() > 0; ++n) {
                w.Step(b.p, at, kTick); w.Wait();
                const std::vector<float> now = beds();
                if (now != was) { if (winFirst < 0) winFirst = n; winLast = n; }
                was = now;
            }
        }
        std::printf("[ s0front ] stroke of %.0f m: the ground opens in the spot at tick %d (last %d), in the window from tick %d to %d\n",
                    radius, spotFirst, spotLast, winFirst, winLast);
        EXPECT_GT(spotFirst, 0);
        EXPECT_GT(winFirst, 0);
    }
}
#endif

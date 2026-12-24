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
#include <atomic>
#include <string>
#include <thread>
#include <mutex>
namespace swe { extern thread_local int gX; }

namespace {

constexpr int kN = 128, kOrigin = 192;           // columns a side; the window's first region column
constexpr int kGate = 52, kX0 = 4, kX1 = 120;    // the plug's column; the open columns [kX0, kX1)
constexpr int kMidJ = 64;
constexpr double kTick = 0.025;
// what the studies change: the depth behind the plug, Manning's n (E4) everywhere, the reference's trench walls rough too
struct Setup { double depth = 4.0; int nE4 = 300; double wallsApart = 0; };
thread_local Setup gSet;
using Params = Setup;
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
                const double w0 = std::hypot(u[q], v[q]), n = gSet.nE4 * 1e-4, w = (int)(q % nx) / per >= kGate ? gSet.wallsApart : 0;
                const double radius = w > 0 ? h[q] * w / (w + 2 * h[q]) : h[q]; // hydraulic, of a trench w wide
                const double a = 9.81 * n * n * dt / std::pow(radius, 4.0 / 3.0);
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

struct Row { const char* name; Break r; bool gate; };

void Compare(const char* scene, const Shape& s, bool oneRow) {
    const Trace ref = RunRef(s, oneRow ? 20 : 4, oneRow), coarse = RunRef(s, oneRow ? 10 : 2, oneRow);
    swe::TierConfig flat = s0sites::Config().tier, window = flat, spot;
    flat.maxCells3 = 1; // no room for a box
    std::vector<Row> rows;
    rows.push_back({ "2D only", RunHybrid(s, flat, true), true });
    rows.push_back({ "spot", RunSpot(s), true });
    rows.push_back({ "window", RunWindow(s), true });
    rows.push_back({ "spot + seamKeepsHead", RunHybrid(s, spot, true), false });
    rows.push_back({ "window - seamKeepsHead", RunHybrid(s, window, false), false });
    EXPECT_EQ(rows[0].r.boxAt, -1);
    EXPECT_GT(rows[1].r.ticksInBox, 0) << "the opening is in a 3D box";
    EXPECT_GT(rows[2].r.ticksInBox, 0);
    std::printf("[ s0front ] %s: tick | front m at 1 cm: reference", scene);
    for (const Row& r : rows) std::printf(", %s", r.name);
    std::printf(" | the same at 10 cm\n");
    for (int n = 0; n <= kTicks; ++n) {
        std::printf("[ s0front ] %s %3d |", scene, n);
        for (double thr : { 0.01, 0.1 }) {
            std::printf(" %2d", FrontM(ref.h[(size_t)n], thr));
            for (const Row& r : rows) std::printf(" %2d", FrontM(r.r.t.h[(size_t)n], thr));
            std::printf(" |");
        }
        std::printf("\n");
    }
    for (double thr : { 0.01, 0.1 }) {
        std::printf("[ s0front ] %s, arrival (s) of %.0f cm at 5, 10, 20 m: reference %.3f %.3f %.3f (cells twice as large %.3f %.3f %.3f)\n",
                    scene, thr * 100, Arrival(ref, 5, thr), Arrival(ref, 10, thr), Arrival(ref, 20, thr), Arrival(coarse, 5, thr),
                    Arrival(coarse, 10, thr), Arrival(coarse, 20, thr));
        for (const Row& r : rows) {
            std::printf("[ s0front ] %s,   %-24s", scene, r.name);
            for (int d : { 5, 10, 20 }) {
                const double want = Arrival(ref, d, thr), got = Arrival(r.r.t, d, thr);
                std::printf(" %.3f (%+.1f%%)", got, 100 * (got - want) / want);
                if (r.gate) EXPECT_LT(std::abs(got - want) / want, 0.10) << scene << ", " << r.name << ", " << d << " m, " << thr;
            }
            std::printf("  box at tick %d for %d\n", r.r.boxAt, r.r.ticksInBox);
        }
    }
    for (const Row& r : rows) EXPECT_EQ(r.r.massErr, 0) << r.name;
}

} // namespace

TEST(S0Front, DamAcrossAChannel) { Compare("dam", Dam, true); }
TEST(S0Front, TrenchOutOfALake) { Compare("trench", Trench, false); }
TEST(S0Front, GapOntoAPlain) { Compare("gap", Gap, false); }

// Where the lag in a 3D box comes from; printed, no gate. Depth: one layer of cells or more. n = 0: without any friction.
TEST(S0Front, LagStudy) {
    auto line = [](const char* what, const Shape& s, bool oneRow) {
        const Trace ref = RunRef(s, oneRow ? 20 : 4, oneRow);
        swe::TierConfig flat = s0sites::Config().tier, window = flat;
        flat.maxCells3 = 1;
        const Break two = RunHybrid(s, flat, true), box = RunHybrid(s, window, true);
        std::printf("[ s0front ] study %s, %.0f m deep, n %.2f, 10 cm at 5, 10, 20 m: reference", what, gSet.depth, gSet.nE4 * 1e-4);
        for (int d : { 5, 10, 20 }) std::printf(" %.3f", Arrival(ref, d, 0.1));
        for (const Break* r : { &two, &box }) {
            std::printf(r == &two ? " | 2D" : " | box");
            for (int d : { 5, 10, 20 }) std::printf(" %.3f (%+.3f)", Arrival(r->t, d, 0.1), Arrival(r->t, d, 0.1) - Arrival(ref, d, 0.1));
        }
        std::printf("\n");
    };
    for (double depth : { 1.0, 2.0, 4.0 })
        for (int n : { 0, 300 }) {
            gSet = { depth, n, 0 };
            line("dam", Dam, true);
        }
    gSet = { 4.0, 0, 0 };
    line("trench", Trench, false);
    gSet = { 4.0, 300, 3.0 };
    line("trench, rough walls in the reference", Trench, false);
    gSet = {};
}

namespace {
Shape Wide(int w) { return [w](int i, int j) { return Lake(i, j) || (InX(i) && i >= kGate && j >= 64 - w / 2 && j < 64 - w / 2 + w); }; }
// one box of 3D cells over everything, no 2D grid, no ports; r cells a metre
Trace RunCells(const Shape& s, int r, int64_t* err) {
    const int j0 = 38, nj = 52, nz = 6;
    swe::Config3 c3; c3.nx = 124 * r; c3.ny = nj * r; c3.nz = nz * r; c3.cellMm = 1000 / r; c3.manningE4 = gSet.nE4;
    swe::Cells c(c3);
    auto each = [&](const std::function<void(int, int, int, int, int)>& f) {
        for (int k = 0; k < c3.nz; ++k) for (int j = 0; j < c3.ny; ++j) for (int i = 0; i < c3.nx; ++i) f(i, j, k, i / r, j0 + j / r);
    };
    each([&](int i, int j, int k, int I, int J) { if (!s(I, J) || I == kGate) c.setSolid(i, j, k, true); });
    each([&](int i, int j, int k, int I, int J) { if (s(I, J) && I < kGate && (k + 1) <= gSet.depth * r + 0.01) c.setFillUm(i, j, k, c.capUm()); });
    for (int n = 0; n < 40; ++n) c.step(25000);
    each([&](int i, int j, int k, int I, int J) { if (I == kGate && s(I, J)) c.setSolid(i, j, k, false); });
    Trace t;
    auto row = [&] {
        std::vector<double> h;
        for (int I = kGate + 1; I < kX1; ++I) {
            double sum = 0;
            for (int k = 0; k < c3.nz; ++k) for (int a = 0; a < r; ++a) for (int b = 0; b < r; ++b) sum += c.fillUm(I * r + a, (kMidJ - j0) * r + b, k) * 1e-6;
            h.push_back(sum / (r * r));
        }
        return h;
    };
    t.h.push_back(row());
    for (int n = 0; n < kTicks; ++n) { c.step(25000); t.h.push_back(row()); }
    *err = c.massErrorUm();
    return t;
}
} // namespace
TEST(S0Front, BoxStudy) {
    struct Case { std::string name; Shape s; bool oneRow; Params set; int x, mode; Trace t; int64_t err = 0; };
    std::vector<Case> cs;
    for (int n : { 0, 300 })
        for (int w : { 0, 3, 6, 12 }) {
            const Shape s = w ? Wide(w) : Shape(Dam);
            auto add = [&](const char* what, int x, int mode, double walls = 0) {
                char b[128]; std::snprintf(b, sizeof b, "n %3d %s %2d | %-22s", n, w ? "trench" : "dam   ", w, what);
                cs.push_back({ b, s, w == 0, Params{ 4.0, n, walls }, x, mode, {}, 0 });
            };
            add("reference", 0, w == 0 ? 20 : 4);
            if (w && n) add("reference rough walls", 0, 4, w);
            add("2D", 0, 100);
            add("tier box", 0, 101);
            add("cells 1 m", 0, 201);
            add("cells 0.5 m", 0, 202);
            if (w == 12) continue;
            add("cells airborne off", 1, 201);
            add("cells no full side mix", 2, 201);
            add("cells no vert mix", 4, 201);
            add("cells no mix", 6, 201);
            add("cells no rock Laplace", 8, 201);
            add("cells roof rule off", 16, 201);
            add("cells all", 31, 201);
        }
    std::atomic<size_t> next{ 0 };
    std::vector<std::thread> ts;
    for (int q = 0; q < 6; ++q) ts.emplace_back([&] {
        for (size_t i; (i = next++) < cs.size();) {
            Case& c = cs[i]; gSet = c.set; swe::gX = c.x;
            if (c.mode < 100) c.t = RunRef(c.s, c.mode, c.oneRow);
            else if (c.mode < 200) { swe::TierConfig t = s0sites::Config().tier; if (c.mode == 100) t.maxCells3 = 1; Break b = RunHybrid(c.s, t, true); c.t = b.t; c.err = b.massErr; }
            else c.t = RunCells(c.s, c.mode - 200, &c.err);
        }
    });
    for (auto& t : ts) t.join();
    double r[3] = {}; 
    for (Case& c : cs) {
        double a[3]; const int d[3] = { 5, 10, 20 };
        for (int q = 0; q < 3; ++q) a[q] = Arrival(c.t, d[q], 0.1);
        if (c.mode < 100) for (int q = 0; q < 3; ++q) r[q] = a[q];
        std::printf("[ study ] %s %.3f %.3f %.3f | lag %+.3f %+.3f %+.3f | 5-20 %+.1f%% | h5 at 4 s %.2f mass %lld\n", c.name.c_str(), a[0], a[1], a[2], a[0] - r[0], a[1] - r[1], a[2] - r[2],
                    100 * ((a[2] - a[0]) / (r[2] - r[0]) - 1), c.t.h[160][5], (long long)c.err);
    }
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
            s0spot::Install(std::make_unique<s0spot::Spot>(std::move(in)), b.p.id);
            const TerrainEdit e = b.dig(radius);
            s0spot::TerrainEdited(b.p, &e, 1);
            for (int n = 1; n <= 400 && (n == 1 || s0spot::WaitingColumns() > 0); ++n)
                if (s0spot::SendEditedColumns(b.p).changed > 0) { if (spotFirst < 0) spotFirst = n; spotLast = n; } // once a tick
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

#ifndef STACK_SPHERE_REPORT_H
#define STACK_SPHERE_REPORT_H

// (#2516 planet gate 1) Does the cube show in the rivers? Statistics near edges and corners against face middles, and pictures.
// Reading only (floats are fine here). The pass marks T3 and T4 are those of the note 2026-12-27-sphere-gate1.md, set before
// the first run.
#include <map>
#include "frame.h"
#include "sphere_rivers.h"

namespace stack {

using Vec = std::array<double, 3>;
inline double Dot(const Vec& a, const Vec& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline Vec UnitVec(Vec a) { const double l = std::sqrt(Dot(a, a)); for (double& v : a) v /= std::max(1e-12, l); return a; }
inline Vec Less(const Place3& a, const Place3& b) { return { (double)(a[0] - b[0]), (double)(a[1] - b[1]), (double)(a[2] - b[2]) }; }
inline Vec Cross(const Vec& a, const Vec& b) { return { a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] }; }
inline double Degrees(const Vec& a, const Vec& b) { return std::acos(std::clamp(Dot(UnitVec(a), UnitVec(b)), -1.0, 1.0)) * 57.29577951308232; }

struct Mean { double sum = 0, squares = 0; size_t n = 0; void add(double v) { sum += v; squares += v * v; ++n; } double mean() const { return n ? sum / n : 0; } double sd() const { return n > 1 ? std::sqrt(std::max(0.0, squares / n - mean() * mean())) : 0; } };

constexpr int64_t kRiverFrom = 500000; // m2, rain-weighted
constexpr int kReach = 4, kControl = 6; // steps up and down a river; cells from an edge to its control lines
constexpr double kDisc = 2500;          // m
constexpr double kFollow = 1200, kBeside = 150; // m, T3b

struct SphereStats {
    enum { kMiddle = 0, kEdge, kCorner, kZones };
    enum { kSlope = 0, kGrid, kDensity, kBasin, kLand, kHeight, kValues };
    Mean disc[kZones][kValues];
    struct Line { Mean turn; size_t far = 0, stays = 0; size_t river = 0, along = 0, land = 0; } line[2]; // 0: controls, 1: edges
    std::vector<std::array<double, 10>> seeds; // river, along, land of the controls, then of the edges, then far, stays of both; one a seed: rivers in a world hang together, worlds do not
    size_t part[2][5][2][2] = {}; // of the river nodes on a line: [controls, edges][fifth from its middle to its end][flowing to the middle, to the end][all, along]
    // --split, no mark: the T3 counts on lines 0, 1, 2, ... cells from the edges, and apart for rivers in standing water.
    enum { kLandNodes = 0, kDry, kDryAlong, kWet, kWetAlong, kDryFar, kDryStays, kWetFar, kWetStays, kCounts };
    static constexpr int kLines[8] = { 0, 1, 2, 3, 4, 6, 8, 12 };
    std::vector<std::array<std::array<double, kCounts>, 8>> split; bool wantSplit = false; // one a seed
    Mean climb, deep, silt; double climbMost = 0; // mm: standing water above its outlet, its depth, sediment
    // With --split, no mark: the rivers' grid excess, for the way the ground of every dry land node falls (a plane fitted to it and
    // its neighbours), face by face; and the same on heights that are a hash of the name, which is what the cells' shape alone
    // gives. axis: cos and sin of twice the angle to the face's i direction, and the count.
    struct Aspect { double up = 0, n = 0, up2 = 0, n2 = 0; std::vector<std::array<double, 2>> seeds; };
    Aspect aspect[2][6]; double axis[6][3] = {}; // [ground, hash][face]
    size_t lost = 0;       // land nodes whose way down does not end in the sea

    void add(const SphereGraph& g, const SphereTable& t, const SphereRivers& r) {
        const CubeSphere& s = g.s; const int n = s.n;
        std::vector<int32_t> donor(g.slots, -1); std::vector<int64_t> basinArea(g.slots, 0);
        for (size_t c = 0; c < g.slots; ++c) {
            if (!g.here(c) || r.sea[c]) continue;
            const int32_t d = r.rcv[c];
            if (d < 0) { ++lost; continue; }
            size_t at = c, steps = 0; while (r.rcv[at] >= 0 && ++steps <= g.slots) at = (size_t)r.rcv[at];
            if (!r.sea[at]) ++lost;
            int32_t& best = donor[(size_t)d];
            if (best < 0 || r.area[c] > r.area[best] || (r.area[c] == r.area[best] && g.name(c) < g.name((size_t)best))) best = (int32_t)c;
            basinArea[(size_t)g.slot(r.basin[c])] += t.area[g.inFace(c)];
        }
        auto walk = [&](size_t c, bool up, int steps) -> int64_t { for (int k = 0; k < steps; ++k) { const int32_t o = up ? donor[c] : r.rcv[c]; if (o < 0) return -1; c = (size_t)o; } return (int64_t)c; };
        // T4: 26 discs
        for (int x = -1; x <= 1; ++x) for (int y = -1; y <= 1; ++y) for (int z = -1; z <= 1; ++z) {
            const int kind = std::abs(x) + std::abs(y) + std::abs(z); if (!kind) continue;
            const Place3 mid = s.place(Cube{ x * n, y * n, z * n });
            Mean slope, basin, height; double all = 0, land = 0, rivers = 0, cover = 0; size_t hits = 0, dirs = 0;
            for (size_t c = 0; c < g.slots; ++c) {
                if (!g.here(c) || std::abs(r.at[c][0] - mid[0]) > kDisc * 1000 || std::abs(r.at[c][1] - mid[1]) > kDisc * 1000 || std::abs(r.at[c][2] - mid[2]) > kDisc * 1000 || Length(r.at[c], mid) > kDisc * 1000) continue;
                const double a = t.area[g.inFace(c)]; all += a; height.add(r.h[c] / 1000.0);
                if (r.sea[c]) continue;
                land += a;
                const size_t d = (size_t)r.rcv[c]; const double len = (double)Length(r.at[c], r.at[d]);
                slope.add(std::max(0, r.h[c] - r.h[d]) * 1000.0 / std::max(len, s.cell * 200.0));
                basin.add(std::log2(basinArea[(size_t)g.slot(r.basin[c])] / 1e6));
                if (r.area[c] < kRiverFrom) continue;
                rivers += len / 1000;
                const int64_t e = walk(c, false, kReach); if (e < 0) continue;
                const Vec up = UnitVec(Less(r.at[c], Place3{ 0, 0, 0 })); const Place3 p = s.place(g.cube(c));
                auto flat = [&](Vec v) { const double q = Dot(v, up); for (int k = 0; k < 3; ++k) v[k] -= q * up[k]; return v; };
                const Vec way = flat(Less(r.at[(size_t)e], r.at[c]));
                bool hit = false; int links = 0;
                g.next(c, [&](size_t o) { ++links; hit = hit || Degrees(way, flat(Less(s.place(g.cube(o)), p))) <= 11.25; }); // no two sectors meet: links stand 30 degrees apart or more
                ++dirs; hits += hit; cover += links * 22.5 / 360;
            }
            if (land < all / 4) continue;
            Mean* q = disc[kind - 1];
            q[kSlope].add(slope.mean()); q[kDensity].add(rivers / (land / 1e6) / 1000); q[kBasin].add(basin.mean()); q[kLand].add(land / all); q[kHeight].add(height.mean());
            if (dirs >= 10) q[kGrid].add((hits - cover) / dirs);
        }
        // T3: the edges and their control lines, away from the corners
        const Line before[2] = { line[0], line[1] };
        auto look = [&](size_t c, int which, int k, const Vec& plane, auto&& same, auto&& along) {
            if (r.sea[c]) return;
            Line& l = line[which]; ++l.land;
            if (r.area[c] < kRiverFrom) return;
            const bool on = same((size_t)r.rcv[c]); ++l.river; l.along += on;
            const int64_t down = walk(c, false, kReach);
            if (down >= 0) { size_t* q = part[which][std::min(4, std::abs(2 * k - n) * 5 / (n - 4 * kControl + 1))][std::abs(2 * along((size_t)down) - n) > std::abs(2 * k - n)]; ++q[0]; q[1] += on; }
            // T3b: is the river still at the line's great circle further down?
            size_t e = c; while (!r.sea[e] && Length(r.at[e], r.at[c]) < kFollow * 1000) e = (size_t)r.rcv[e];
            if (!r.sea[e]) { ++l.far; l.stays += std::abs(Dot(plane, Less(r.at[e], Place3{ 0, 0, 0 }))) <= kBeside * 1000; }
            const int64_t a = walk(c, true, kReach), b = walk(c, false, kReach);
            if (a >= 0 && b >= 0) l.turn.add(Degrees(Less(r.at[c], r.at[(size_t)a]), Less(r.at[(size_t)b], r.at[c])));
        };
        for (int f = 0; f < 6; ++f)
            for (int side = 0; side < 4; ++side)
                for (int k = 2 * kControl; k <= n - 2 * kControl; ++k)
                    for (int which = 0; which < 2; ++which) {
                        const int off = which ? 0 : kControl, fix = side & 1 ? n - off : off;
                        const size_t c = (size_t)g.slot(s.name(side < 2 ? s.cube(f, fix, k) : s.cube(f, k, fix)));
                        if (which && (int)(g.name(c) / g.face) != f) continue; // an edge once
                        const Vec plane = UnitVec(Cross(Less(s.place(side < 2 ? s.cube(f, fix, 0) : s.cube(f, 0, fix)), Place3{ 0, 0, 0 }), Less(s.place(side < 2 ? s.cube(f, fix, n) : s.cube(f, n, fix)), Place3{ 0, 0, 0 })));
                        look(c, which, k, plane, [&](size_t o) { const Cube p = g.cube(o); if (!s.on(p, f)) return false; int i, j; s.at(p, f, i, j); return (side < 2 ? i : j) == fix; },
                             [&](size_t o) { // the place along the line; the same number on both faces of an edge, up to its sign
                                 const Cube p = g.cube(o), a = side < 2 ? s.cube(f, fix, n) : s.cube(f, n, fix), b = side < 2 ? s.cube(f, fix, 0) : s.cube(f, 0, fix);
                                 int axis = 0; while (a[axis] == b[axis]) ++axis;
                                 return a[axis] > b[axis] ? (p[axis] + n) / 2 : (n - p[axis]) / 2; });
                    }
        if (wantSplit) { countSplit(g, r); countAspect(g, r); }
        std::array<double, 10> now;
        for (int w = 0; w < 2; ++w) { now[w * 3] = (double)(line[w].river - before[w].river); now[w * 3 + 1] = (double)(line[w].along - before[w].along); now[w * 3 + 2] = (double)(line[w].land - before[w].land); now[6 + w * 2] = (double)(line[w].far - before[w].far); now[7 + w * 2] = (double)(line[w].stays - before[w].stays); }
        seeds.push_back(now);
    }
    void countAspect(const SphereGraph& g, const SphereRivers& r) {
        const CubeSphere& s = g.s; double sum[2][6] = {}, count[2][6] = {};
        for (size_t c = 0; c < g.slots; ++c) {
            if (!g.here(c) || r.sea[c] || r.fill[c] > r.h[c]) continue;
            const int f = (int)(g.name(c) / g.face); const Cube here = g.cube(c); const Place3 p = s.place(here);
            const Vec up = UnitVec(Less(r.at[c], Place3{ 0, 0, 0 }));
            auto flat = [&](Vec v) { const double q = Dot(v, up); for (int k = 0; k < 3; ++k) v[k] -= q * up[k]; return v; };
            int i, j; s.at(here, f, i, j);
            const Vec e1 = UnitVec(flat(Less(s.place(s.cube(f, i < s.n ? i + 1 : i - 1, j)), p))), e2 = Cross(up, e1);
            for (int what = 0; what < 2; ++what) {
                auto height = [&](size_t o) { return what ? (double)(Hash32((uint64_t)g.name(o) * 0x9e3779b185ebca87ull ^ seeds.size()) % 10000) : (double)r.h[o]; };
                double m = 1, x = 0, y = 0, z = 0, xx = 0, xy = 0, yy = 0, xz = 0, yz = 0; const double z0 = height(c);
                g.next(c, [&](size_t o) {
                    const Vec d = Less(r.at[o], r.at[c]); const double a = Dot(d, e1), b = Dot(d, e2), h = height(o) - z0;
                    ++m; x += a; y += b; z += h; xx += a * a; xy += a * b; yy += b * b; xz += a * h; yz += b * h;
                });
                xx -= x * x / m; xy -= x * y / m; yy -= y * y / m; xz -= x * z / m; yz -= y * z / m;
                const double det = xx * yy - xy * xy, gx = (xz * yy - yz * xy) / det, gy = (yz * xx - xz * xy) / det;
                if (det <= 0 || (gx == 0 && gy == 0)) continue;
                Vec way; for (int k = 0; k < 3; ++k) way[k] = -(gx * e1[k] + gy * e2[k]);
                bool hit = false; int links = 0;
                g.next(c, [&](size_t o) { ++links; hit = hit || Degrees(way, flat(Less(s.place(g.cube(o)), p))) <= 11.25; });
                sum[what][f] += hit - links * 22.5 / 360; ++count[what][f];
                if (!what) { const double t = 2 * std::atan2(-gy, -gx); axis[f][0] += std::cos(t); axis[f][1] += std::sin(t); ++axis[f][2]; }
            }
        }
        for (int what = 0; what < 2; ++what) for (int f = 0; f < 6; ++f) {
            Aspect& a = aspect[what][f]; a.up += sum[what][f]; a.n += count[what][f]; a.seeds.push_back({ sum[what][f], count[what][f] });
        }
    }
    void printAspect() const {
        for (int f = 0; f < 6; ++f) {
            double v[2] = {}, e[2] = {};
            for (int what = 0; what < 2; ++what) {
                const Aspect& a = aspect[what][f]; if (a.n <= 0) continue;
                v[what] = a.up / a.n; double q = 0; for (const auto& s : a.seeds) { const double d = s[0] - v[what] * s[1]; q += d * d; } e[what] = std::sqrt(q) / a.n;
            }
            const double m = std::max(1.0, axis[f][2]);
            printf("aspect face %d: grid excess %+.4f +- %.4f, hashed heights %+.4f +- %.4f (%.0f nodes); main axis %.0f deg from the face's i, strength %.3f\n", f, v[0], e[0], v[1], e[1], aspect[0][f].n,
                   std::atan2(axis[f][1], axis[f][0]) * 28.6478897565, std::hypot(axis[f][0], axis[f][1]) / m);
        }
    }
    void countSplit(const SphereGraph& g, const SphereRivers& r) {
        const CubeSphere& s = g.s; const int n = s.n; split.push_back({});
        for (size_t c = 0; c < g.slots; ++c) { // how far standing water stands above the place it runs out at
            if (!g.here(c) || r.sea[c]) continue;
            silt.add(r.sed[c]); if (r.fill[c] <= r.h[c]) continue;
            size_t e = c; while (!r.sea[e] && r.fill[e] > r.h[e]) e = (size_t)r.rcv[e];
            const double up = r.fill[c] - r.fill[e]; climb.add(up); climbMost = std::max(climbMost, up); deep.add(r.fill[c] - r.h[c]);
        }
        auto wet = [&](size_t c) { return r.fill[c] > r.h[c]; };
        for (int l = 0; l < 8; ++l) for (int f = 0; f < 6; ++f) for (int side = 0; side < 4; ++side) {
            const int fix = side & 1 ? n - kLines[l] : kLines[l];
            const Vec plane = UnitVec(Cross(Less(s.place(side < 2 ? s.cube(f, fix, 0) : s.cube(f, 0, fix)), Place3{ 0, 0, 0 }), Less(s.place(side < 2 ? s.cube(f, fix, n) : s.cube(f, n, fix)), Place3{ 0, 0, 0 })));
            for (int k = 2 * kControl; k <= n - 2 * kControl; ++k) {
                const size_t c = (size_t)g.slot(s.name(side < 2 ? s.cube(f, fix, k) : s.cube(f, k, fix)));
                if ((!l && (int)(g.name(c) / g.face) != f) || r.sea[c]) continue;
                auto& v = split.back()[l]; ++v[kLandNodes];
                if (r.area[c] < kRiverFrom) continue;
                const size_t d = (size_t)r.rcv[c]; const Cube p = g.cube(d); int i = -1, j = -1; if (s.on(p, f)) s.at(p, f, i, j);
                const bool on = (side < 2 ? i : j) == fix, pool = wet(c) || wet(d);
                ++v[pool ? kWet : kDry]; v[pool ? kWetAlong : kDryAlong] += on;
                bool any = wet(c); size_t e = c; while (!r.sea[e] && Length(r.at[e], r.at[c]) < kFollow * 1000) { e = (size_t)r.rcv[e]; any = any || (!r.sea[e] && wet(e)); }
                if (r.sea[e]) continue;
                ++v[any ? kWetFar : kDryFar]; v[any ? kWetStays : kDryStays] += std::abs(Dot(plane, Less(r.at[e], Place3{ 0, 0, 0 }))) <= kBeside * 1000;
            }
        }
    }
    // The ratio of two sums of counts on line l and its standard error by seed.
    std::pair<double, double> ratio(int l, std::initializer_list<int> up, std::initializer_list<int> down) const {
        std::vector<std::array<double, 2>> q; double x = 0, y = 0, e = 0;
        for (const auto& v : split) { double a = 0, b = 0; for (int k : up) a += v[l][k]; for (int k : down) b += v[l][k]; q.push_back({ a, b }); x += a; y += b; }
        if (y <= 0) return { 0, 0 };
        for (const auto& v : q) { const double d = v[0] - x / y * v[1]; e += d * d; }
        return { x / y, std::sqrt(e) / y };
    }
    // Line 0 less line 1 and its standard error by seed: the pull of the edge without the smooth change of the cells' shape.
    std::pair<double, double> step(std::initializer_list<int> up, std::initializer_list<int> down) const {
        double x[2] = {}, y[2] = {}, e = 0;
        auto sum = [&](const auto& v, std::initializer_list<int> of) { double a = 0; for (int k : of) a += v[k]; return a; };
        for (const auto& v : split) for (int l = 0; l < 2; ++l) { x[l] += sum(v[l], up); y[l] += sum(v[l], down); }
        if (y[0] <= 0 || y[1] <= 0) return { 0, 0 };
        for (const auto& v : split) { double d = 0; for (int l = 0; l < 2; ++l) d += (l ? -1 : 1) * (sum(v[l], up) - x[l] / y[l] * sum(v[l], down)) / y[l]; e += d * d; }
        return { x[0] / y[0] - x[1] / y[1], std::sqrt(e) };
    }
    void printSplit() const {
        const auto all = step({ kDryAlong, kWetAlong }, { kDry, kWet }), dry = step({ kDryAlong }, { kDry }), beside = step({ kDryStays, kWetStays }, { kDryFar, kWetFar });
        printf("line 0 - line 1: along %+.4f +- %.4f, dry %+.4f +- %.4f, beside 1.2 km on %+.4f +- %.4f\n", all.first, all.second, dry.first, dry.second, beside.first, beside.second);
        printf("standing water: %zu of %zu land nodes, %.0f mm deep; above its outlet %.1f mm in the mean, %.0f at most; sediment %.0f mm a land node\n", climb.n, silt.n, deep.mean(), climb.mean(), climbMost, silt.mean());
        printf("split: cells from the edge | river nodes a land node | along: all, dry, in standing water | beside 1.2 km on: all, dry way, way through water | share in water\n");
        for (int l = 0; l < 8; ++l) {
            printf("  %2d |", kLines[l]);
            for (const auto& [a, b] : { ratio(l, { kDry, kWet }, { kLandNodes }), ratio(l, { kDryAlong, kWetAlong }, { kDry, kWet }), ratio(l, { kDryAlong }, { kDry }), ratio(l, { kWetAlong }, { kWet }), ratio(l, { kDryStays, kWetStays }, { kDryFar, kWetFar }), ratio(l, { kDryStays }, { kDryFar }), ratio(l, { kWetStays }, { kWetFar }), ratio(l, { kWet }, { kDry, kWet }) })
                printf(" %.4f +- %.4f |", a, b);
            printf("\n");
        }
    }

    // The standard error of sum(a) / sum(b) over the seeds.
    double error(int a, int b) const {
        double x = 0, y = 0, e = 0; for (const auto& v : seeds) { x += v[a]; y += v[b]; }
        if (y <= 0 || seeds.size() < 2) return 0;
        for (const auto& v : seeds) { const double d = v[a] - x / y * v[b]; e += d * d; }
        return std::sqrt(e * seeds.size() / (seeds.size() - 1.0)) / y;
    }

    bool print() const {
        static const char* zone[] = { "middle", "edge", "corner" };
        static const char* what[] = { "slope permille", "grid excess", "drainage km/km2", "basin log2 km2", "(land share)", "(height m)" };
        bool ok = lost == 0;
        printf("T2 land nodes without a way to the sea: %zu %s\n", lost, lost ? "FAIL" : "pass");
        const Line &a = line[0], &b = line[1];
        const double turn = b.turn.mean() - a.turn.mean(), se = std::sqrt(a.turn.sd() * a.turn.sd() / std::max<size_t>(1, a.turn.n) + b.turn.sd() * b.turn.sd() / std::max<size_t>(1, b.turn.n));
        const double along = (double)b.along / std::max<size_t>(1, b.river) - (double)a.along / std::max<size_t>(1, a.river);
        const double share = ((double)b.river / std::max<size_t>(1, b.land)) / std::max(1e-9, (double)a.river / std::max<size_t>(1, a.land));
        const bool t1 = std::abs(turn) <= 3, t2 = std::abs(along) <= 0.03, t3 = share >= 0.9 && share <= 1.1;
        printf("T3 turn at an edge %.1f deg (%zu), at the controls %.1f (%zu), difference %.2f +- %.2f %s\n", b.turn.mean(), b.turn.n, a.turn.mean(), a.turn.n, turn, se, t1 ? "pass" : "FAIL");
        printf("T3 river nodes that run on along the line: edge %.3f of %zu, controls %.3f of %zu, difference %.3f +- %.3f by seed %s\n", (double)b.along / std::max<size_t>(1, b.river), b.river, (double)a.along / std::max<size_t>(1, a.river), a.river, along, std::hypot(error(1, 0), error(4, 3)), t2 ? "pass" : "FAIL");
        printf("T3 river nodes a land node: edge %.4f, controls %.4f, ratio %.3f +- %.3f by seed %s\n", (double)b.river / std::max<size_t>(1, b.land), (double)a.river / std::max<size_t>(1, a.land), share, share * std::hypot(error(0, 2) * a.land / std::max<size_t>(1, a.river), error(3, 5) * b.land / std::max<size_t>(1, b.river)), t3 ? "pass" : "FAIL");
        const double stays = (double)b.stays / std::max<size_t>(1, b.far) - (double)a.stays / std::max<size_t>(1, a.far); const bool t4 = std::abs(stays) <= 0.03;
        printf("T3b rivers still beside the line 1.2 km on: edge %.3f of %zu, controls %.3f of %zu, difference %.3f +- %.3f by seed %s\n", (double)b.stays / std::max<size_t>(1, b.far), b.far, (double)a.stays / std::max<size_t>(1, a.far), a.far, stays, std::hypot(error(7, 6), error(9, 8)), t4 ? "pass" : "FAIL");
        ok = ok && t4;
        for (int to = 0; to < 2; ++to) {
            printf("   along the line, flowing to the line's %s, by fifths from its middle to its end, edge - controls:", to ? "end" : "middle");
            for (int q = 0; q < 5; ++q) { const auto &e = part[1][q][to], &c = part[0][q][to]; printf(" %.3f - %.3f = %+.3f;", (double)e[1] / std::max<size_t>(1, e[0]), (double)c[1] / std::max<size_t>(1, c[0]), (double)e[1] / std::max<size_t>(1, e[0]) - (double)c[1] / std::max<size_t>(1, c[0])); }
            printf("\n");
        }
        ok = ok && t1 && t2 && t3;
        for (int v = 0; v < kValues; ++v) {
            const Mean& m = disc[kMiddle][v]; const double sd = std::max(1e-12, m.sd());
            printf("T4 %-16s middle %.4f sd %.4f (%zu)", what[v], m.mean(), sd, m.n);
            for (int z = kEdge; z < kZones; ++z) {
                const Mean& o = disc[z][v]; const double d = (o.mean() - m.mean()) / sd, e = std::sqrt(1.0 / std::max<size_t>(1, m.n) + o.sd() * o.sd() / (sd * sd) / std::max<size_t>(1, o.n));
                const bool good = std::abs(d) <= 0.25;
                printf("; %s %.4f (%zu) %+.2f +- %.2f sd%s", zone[z], o.mean(), o.n, d, e, v >= kLand ? "" : good ? " pass" : " FAIL");
                if (v < kLand) ok = ok && good;
            }
            printf("\n");
        }
        return ok;
    }
};

// The ground seen from straight above `middle` (any length), `half` m from the picture's middle to its side: the plain picture, and
// beside it the same with the cube's edges in red. Heights bilinear between the nodes' grid points, on whichever face a point is.
inline void SpherePicture(const SphereGraph& g, const SphereRivers& r, Vec middle, double half, int px, const std::string& path) {
    const CubeSphere& s = g.s; const double R = (double)s.radius, mpp = 2 * half / px;
    const Vec up = UnitVec(middle), east = UnitVec(Cross(std::abs(up[2]) > 0.9 ? Vec{ 0, 1, 0 } : Vec{ 0, 0, 1 }, up)), north = Cross(up, east);
    const size_t P = (size_t)px * px;
    std::vector<double> h(P, NAN); std::vector<uint8_t> kind(P, 0), face(P, 255);
    for (int y = 0; y < px; ++y)
        for (int x = 0; x < px; ++x) {
            const double a = (x + 0.5) * mpp - half, b = half - (y + 0.5) * mpp, z2 = R * R - a * a - b * b;
            if (z2 <= 0) continue;
            Vec d; for (int k = 0; k < 3; ++k) d[k] = a * east[k] + b * north[k] + std::sqrt(z2) * up[k];
            int f = 0; double most = -1; for (int k = 0; k < 6; ++k) { const double v = d[k >> 1] * CubeSphere::Sign(k); if (v > most) { most = v; f = k; } }
            const int A = CubeSphere::Axis(f);
            const double u = (std::atan(d[(A + 1) % 3] / most) / 1.5707963267948966 + 0.5) * s.n, v = (std::atan(CubeSphere::Sign(f) * d[(A + 2) % 3] / most) / 1.5707963267948966 + 0.5) * s.n;
            const int i = std::clamp((int)u, 0, s.n - 1), j = std::clamp((int)v, 0, s.n - 1); const double p = std::clamp(u - i, 0.0, 1.0), q = std::clamp(v - j, 0.0, 1.0);
            const size_t o = (size_t)g.placeOf[f] * g.face + (size_t)j * g.side + i;
            const size_t n[4] = { (size_t)g.real[o], (size_t)g.real[o + 1], (size_t)g.real[o + g.side], (size_t)g.real[o + g.side + 1] };
            const double w[4] = { (1 - p) * (1 - q), p * (1 - q), (1 - p) * q, p * q };
            double sum = 0, lake = 0; for (int k = 0; k < 4; ++k) { sum += w[k] * r.h[n[k]]; lake += w[k] * (r.sea[n[k]] ? 0 : r.fill[n[k]] - r.h[n[k]]); }
            const size_t c = (size_t)y * px + x; h[c] = sum / 1000; face[c] = (uint8_t)f;
            size_t near = 0; for (size_t k = 1; k < 4; ++k) if (w[k] > w[near]) near = k;
            kind[c] = r.sea[n[near]] ? 1 : lake > 1000 ? 2 : 0;
        }
    std::vector<uint8_t> rgb(P * 2 * 3, 255);
    auto put = [&](int x, int y, int side, const uint8_t* q) { if (x >= 0 && y >= 0 && x < px && y < px) std::copy(q, q + 3, &rgb[((size_t)y * px * 2 + x + side * px) * 3]); };
    const int k = std::max(1, (int)std::lround(s.cell * 0.4 / mpp));
    for (int y = 0; y < px; ++y)
        for (int x = 0; x < px; ++x) {
            const size_t c = (size_t)y * px + x; if (std::isnan(h[c])) continue;
            const int x0 = std::max(0, x - k), x1 = std::min(px - 1, x + k), y0 = std::max(0, y - k), y1 = std::min(px - 1, y + k);
            double gx = (h[(size_t)y * px + x1] - h[(size_t)y * px + x0]) / ((x1 - x0) * mpp), gy = (h[(size_t)y0 * px + x] - h[(size_t)y1 * px + x]) / ((y1 - y0) * mpp);
            if (std::isnan(gx)) gx = 0;
            if (std::isnan(gy)) gy = 0;
            const Vec nrm = UnitVec({ -gx * 2.5, -gy * 2.5, 1 }); const double light = std::clamp(Dot(nrm, UnitVec({ -1, 1, 1.2 })), 0.0, 1.0) * 0.85 + 0.15, t = std::clamp(h[c] / 700, 0.0, 1.0);
            double q[3] = { (120 + 110 * t) * 1.15 * light, (150 + 60 * t) * 1.15 * light, (95 + 75 * t) * 1.15 * light };
            if (kind[c] == 1) { q[0] = 60; q[1] = 95; q[2] = 140; } else if (kind[c] == 2) { q[0] = 110; q[1] = 160; q[2] = 205; }
            const uint8_t out[3] = { (uint8_t)std::min(255.0, q[0]), (uint8_t)std::min(255.0, q[1]), (uint8_t)std::min(255.0, q[2]) };
            put(x, y, 0, out); put(x, y, 1, out);
        }
    for (size_t c = 0; c < g.slots; ++c) {
        if (!g.here(c) || r.rcv[c] < 0 || r.area[c] < kRiverFrom) continue;
        const Vec a = Less(r.at[c], Place3{ 0, 0, 0 }), b = Less(r.at[(size_t)r.rcv[c]], Place3{ 0, 0, 0 });
        if (Dot(a, up) < 0) continue;
        const uint8_t blue[3] = { 25, 70, 150 }; const int wide = r.area[c] > 20000000 ? 2 : r.area[c] > 4000000 ? 1 : 0;
        for (int m = 0; m <= 60; ++m) {
            Vec p; for (int e = 0; e < 3; ++e) p[e] = (a[e] + (b[e] - a[e]) * m / 60) / 1000;
            const int x = (int)std::floor((Dot(p, east) + half) / mpp), y = (int)std::floor((half - Dot(p, north)) / mpp);
            for (int v = -wide; v <= wide; ++v) for (int w = -wide; w <= wide; ++w) for (int side = 0; side < 2; ++side) put(x + w, y + v, side, blue);
        }
    }
    const uint8_t red[3] = { 220, 30, 30 };
    for (int y = 1; y < px; ++y) for (int x = 1; x < px; ++x) { const size_t c = (size_t)y * px + x; if (face[c] != face[c - 1] || face[c] != face[c - px]) put(x, y, 1, red); }
    WritePng(path, px * 2, px, rgb);
}

} // namespace stack

#endif // STACK_SPHERE_REPORT_H

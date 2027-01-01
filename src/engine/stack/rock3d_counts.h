#ifndef STACK_ROCK3D_COUNTS_H
#define STACK_ROCK3D_COUNTS_H

// (#2516, plan A3, docs/notes/terrain-a3-river.md) OFFLINE PROTOTYPE: counts for the river page, from stored fields and from the
// state the 12-31 run left or, with Set::river, the new rule's. OpenBanks: where the page's rule would open a bank, on the
// ground before any wear. NewLines: the page's pass lines. The repaired ones were written down before the new rule's run:
//   - upright water edge, steps between wet neighbours: not worse than before the cut, per site. Before = the untouched ground, once with the
//     file's water and once with the one level; the smaller figure of the two counts.
//   - step at the edge: 0.25 m, real walls and roof lips left out (isWall, isLip), and how much edge that is.
//   - stripes: the cut against the shape the rule asks for (Asked), not against flat rock.
//   - loose flecks: no line any more. "Not worse than before the cut" is met by the 12-31 state at all three sites, whose frayed edge is the
//     fault it was made for. Figures only.
#include "rock3d_open.h"

namespace stack::rock3d {

inline void OpenBanks(const Ground& gr, const River& rv, const char* name) {
    const std::vector<int64_t> flat = NeverRising(rv); const int n = rv.last - rv.first + 1;
    for (int never = 0; never < 2; ++never) for (int side = 0; side < 2; ++side) {
        std::vector<int64_t> over((size_t)n); // lowest contact over the flood, mm
        for (int k = rv.first; k <= rv.last; ++k) {
            const Place& t = rv.line[k]; const int64_t level = never ? flat[(size_t)k] : t.level, flood = level + t.depth * 2981 / 1000, c = LowestContact(gr, t, side, level);
            over[(size_t)(k - rv.first)] = c == INT64_MAX ? INT64_MAX : c - flood;
        }
        const char* lv = never ? "never-rising level" : "stored level"; const char* sd = side ? "right" : "left";
        for (int more = 0; more <= 2; ++more) {
            int open = 0, stretches = 0, gaps = 0, closedIn = 0, shortest = 1000000, full = 0, run = 0, shut = 0; std::string where, holes;
            for (int i = 0; i <= n; ++i) {
                const bool o = i < n && over[(size_t)i] != INT64_MAX && over[(size_t)i] <= more * 1000;
                if (o) { if (!run) { if (open) { ++gaps; closedIn += shut; holes += " " + std::to_string(shut); } ++stretches; where += " " + std::to_string(i); } ++run; ++open; shut = 0; }
                else { if (run) { where += "-" + std::to_string(i - 1); shortest = std::min(shortest, run); full += run >= 20; run = 0; } ++shut; }
            }
            printf("R3 %s open, %s, %s bank, upper limit flood + %d m: %d of %d m, %d stretches (%d of 20 m or more, shortest %d m), %d gaps (%d m closed in them; lengths:%s); metres:%s\n",
                   name, lv, sd, more, open, n, stretches, full, stretches ? shortest : 0, gaps, closedIn, holes.c_str(), where.c_str());
        }
        int h[6] = {}; // lowest contact against the flood
        for (int64_t v : over) ++h[v == INT64_MAX ? 5 : v <= 0 ? 0 : v <= 1000 ? 1 : v <= 2000 ? 2 : v <= 4000 ? 3 : 4];
        printf("R3 %s lowest contact over the water, %s, %s bank, metres by its height over flood: at or under %d, 0 to 1 m %d, 1 to 2 m %d, 2 to 4 m %d, higher %d, none %d\n", name, lv, sd, h[0], h[1], h[2], h[3], h[4], h[5]);
    }
    for (int side = 0; side < 2; ++side) { // how much hangs on "at the surface": the hard cell among the top 1, 2 or 4 of its column
        std::string t3;
        for (int deep : { 1, 2, 4 }) {
            int n2[3] = {};
            for (int k = rv.first; k <= rv.last; ++k) { const Place& t = rv.line[k]; const int64_t c = LowestContact(gr, t, side, t.level, deep); for (int more = 0; more <= 2; ++more) n2[more] += c != INT64_MAX && c <= t.level + t.depth * 2981 / 1000 + more * 1000; }
            t3 += TextFormat(" top %d: %d / %d / %d;", deep, n2[0], n2[1], n2[2]);
        }
        printf("R3 %s open at flood / +1 m / +2 m of %d m, stored level, %s bank, by how deep the hard cell may lie:%s\n", name, n, side ? "right" : "left", t3.c_str());
    }
    for (int k : { 64 }) if (rv.first + k <= rv.last) { // one place, for the export's level: what is drawn at the middle line against the depth the flow asks
        const Place& t = rv.line[rv.first + k]; const int32_t own = gr.level(t.p.x, t.p.y); const double g = gr.height(std::lround(t.p.x / 500.0), std::lround(t.p.y / 500.0)) / 1000.0;
        double low = g; for (int q = -12; q <= 12; ++q) low = std::min(low, gr.height(std::lround((t.p.x - t.uy * q * 500 / 1024) / 500.0), std::lround((t.p.y + t.ux * q * 500 / 1024) / 500.0)) / 1000.0);
        printf("R3 %s metre %d at %lld %lld: area %.1f km2, stored level at the middle %.2f, highest across %.2f, ground at the middle %.2f, lowest across %.2f; water %.2f m deep at the deepest; depth the flow asks %.2f m\n", name, k, (long long)t.p.x / 1000, (long long)t.p.y / 1000, t.area / 1000.0, own == bakedfile::kNoLevel ? 0.0 : own / 1000.0, t.level / 1000.0, g, low, t.level / 1000.0 - low, t.depth / 1000.0);
    }
    double d0 = 0, d1 = 0; for (int k = rv.first; k <= rv.last; ++k) { d0 += rv.line[k].depth; d1 = std::max(d1, (double)(flat[(size_t)k] - rv.line[k].level)); }
    printf("R3 %s depth for the flow, mean %.2f m (flood at 2.98 of it over the water); never-rising level lies %.2f m over the stored one at most in the site\n", name, d0 / n / 1000, d1 / 1000);
}

inline double Share(std::vector<double> v, double q) { if (v.empty()) return 0; std::sort(v.begin(), v.end()); return v[(size_t)((v.size() - 1) * q)]; }

inline void NewLines(const Ground& gr, const River& rv, const Set& s, const Rect& all, const Built& b, const char* name) {
    const Built none; const Look before(gr, rv, s, all, none); Look after(gr, rv, s, all, b), level0(gr, rv, s, all, none); const WallLook wl(before, after); // level0: the untouched ground with the one level
    if (s.river) { OneWater(after); OneWater(level0); }
    const int n = rv.last - rv.first + 1;
    auto site = [&](int k) { return k >= rv.first && k <= rv.last; };

    // Closed banks: bricks beside places with s = 0 (the 12-31 bricks: the line has to say so where the new rule would be closed)
    if (s.river) {
        int64_t lost[2] = {}, gained[2] = {}; int metres[2] = {}; std::set<std::array<int32_t, 3>> bricks; double area = 0;
        for (int k = rv.first; k <= rv.last; ++k) for (int side = 0; side < 2; ++side) metres[side] += !rv.line[k].open[(size_t)side];
        for (const Brick3& q : b.bricks) for (int v = 0; v < 8; ++v) for (int u = 0; u < 8; ++u) {
            const int64_t X = q.x * 8 + u, Y = q.y * 8 + v; const int k = after.near[after.col(X, Y)]; if (!site(k)) continue; const int side = after.right(X, Y, k); if (rv.line[k].open[(size_t)side]) continue;
            bool up = false; for (int z = 0; z < 8; ++z) { const int d = q.dist[(size_t)(z << 6 | v << 3 | u)] - before.dist(X, Y, q.z * 8 + z); lost[side] += d < 0; gained[side] += d > 0; up = up || d > 0; if (d) bricks.insert({ q.x, q.y, q.z }); }
            area += up ? 0.25 : 0;
        }
        printf("R3 %s line closed banks (no cut at all): closed left %d right %d of %d m; stored samples with less rock there: left %lld right %lld: %s; beside that, scree came to rest there: samples with more rock left %lld right %lld, up to %.0f m2, %zu bricks that differ there\n", name, metres[0], metres[1], n, (long long)lost[0], (long long)lost[1], lost[0] + lost[1] ? "MISSED" : "met", (long long)gained[0], (long long)gained[1], area, bricks.size());
    }
    for (int more = 0; !s.river && more <= 2; ++more) {
        std::vector<uint8_t> open((size_t)n * 2);
        for (int k = rv.first; k <= rv.last; ++k) for (int side = 0; side < 2; ++side) { const Place& t = rv.line[k]; const int64_t c = LowestContact(gr, t, side, t.level); open[(size_t)(k - rv.first) * 2 + side] = c != INT64_MAX && c <= t.level + t.depth * 2981 / 1000 + more * 1000; }
        int beside[2] = {}, closed[2] = {};
        for (const Brick3& q : b.bricks) { const int64_t X = q.x * 8 + 4, Y = q.y * 8 + 4; const int k = after.near[after.col(X, Y)]; if (!site(k)) continue; const int side = after.right(X, Y, k); ++beside[side]; closed[side] += !open[(size_t)(k - rv.first) * 2 + side]; }
        printf("R3 %s line closed banks, upper limit flood + %d m: bricks of 12-31 beside closed places left %d of %d, right %d of %d\n", name, more, closed[0], beside[0], closed[1], beside[1]);
    }

    // Columns: rock under the water, water on the worn floor, upright water edges, steps between wet neighbours
    double under = 0, underFile = 0; int over10 = 0, worstK = -1; int64_t worstX = 0, worstY = 0;
    double floor = 0, film = 0, edge[3] = {}, worstStep[3] = {}; int64_t steps[3] = {}, pairs[3] = {}; const Look* looks[3] = { &before, &after, &level0 };
    for (int64_t Y = all.y0 + 1; Y < all.y1 - 1; ++Y) for (int64_t X = all.x0 + 1; X < all.x1 - 1; ++X) {
        const int k = after.near[after.col(X, Y)]; if (!site(k)) continue;
        const int32_t file = gr.level(X * CELL, Y * CELL), own = s.river ? (int32_t)rv.line[k].level : file; const double level = (own == bakedfile::kNoLevel ? rv.line[k].level : own) / 1000.0;
        const double a = WallLook::surface(before, X, Y), z = WallLook::surface(after, X, Y), d = std::abs(std::min(a, level) - std::min(z, level));
        if (file != bakedfile::kNoLevel) underFile = std::max(underFile, std::abs(std::min(a, file / 1000.0) - std::min(z, file / 1000.0)));
        over10 += d > 0.10; if (d > under) { under = d; worstK = k - rv.first; worstX = X; worstY = Y; }
        if (own != bakedfile::kNoLevel && a - z > 0.07 && z < own / 1000.0) { floor += 0.25; film += a >= own / 1000.0 ? 0.25 : 0; }
        for (int q = 0; q < (s.river ? 3 : 2); ++q) {
            const Look& l = *looks[q]; const double here = q == 1 ? z : a; const int32_t mine = l.level(X, Y);
            if (mine == bakedfile::kNoLevel || mine / 1000.0 <= here) continue;
            static constexpr int dx[4] = { 1, -1, 0, 0 }, dy[4] = { 0, 0, 1, -1 };
            for (int e = 0; e < 4; ++e) {
                const int64_t U = X + dx[e], V = Y + dy[e]; const int32_t o = l.level(U, V); const double there = WallLook::surface(l, U, V);
                if (o == bakedfile::kNoLevel || o / 1000.0 <= there) { edge[q] += there < mine / 1000.0 - 0.10 ? 0.5 : 0; continue; }
                if (e != 0 && e != 2) continue; // each wet pair once
                const int m = after.near[after.col(U, V)]; const double fall = m < 0 ? 0 : std::abs(rv.line[k].level - rv.line[m].level) / 1000.0, step = std::abs(mine - o) / 1000.0;
                ++pairs[q]; if (step > fall + 0.10) { ++steps[q]; worstStep[q] = std::max(worstStep[q], step - fall); }
            }
        }
    }
    {
        const int32_t own = gr.level(worstX * CELL, worstY * CELL); int32_t lo = INT32_MAX, hi = INT32_MIN;
        for (int v = -4; v <= 4; ++v) for (int u = -4; u <= 4; ++u) { const int32_t o = gr.level((worstX + u) * CELL, (worstY + v) * CELL); if (o != bakedfile::kNoLevel) { lo = std::min(lo, o); hi = std::max(hi, o); } }
        printf("R3 %s line rock under the water (0.10 m): most %.2f m, %d columns over 0.10 m; worst at metre %d: its own level %.2f (%s), levels within 2 m of it %.2f to %.2f\n", name, under, over10, worstK, own == bakedfile::kNoLevel ? 0.0 : own / 1000.0, own == bakedfile::kNoLevel ? "none stored" : "stored", lo == INT32_MAX ? 0.0 : lo / 1000.0, hi == INT32_MIN ? 0.0 : hi / 1000.0);
        int rises = 0; double sum = 0, most = 0; for (int k = rv.first; k < rv.last; ++k) { const double d = (rv.line[k + 1].level - rv.line[k].level) / 1000.0; if (d > 0) { ++rises; sum += d; most = std::max(most, d); } }
        const std::vector<int64_t> flat = NeverRising(rv); double up = 0; int raised = 0; for (int k = rv.first; k <= rv.last; ++k) { const double d = (flat[(size_t)k] - rv.line[k].level) / 1000.0; up = std::max(up, d); raised += d > 0.01; }
        printf("R3 %s line level never rises downstream: rises on %d of %d m, %.2f m in all, %.3f m in one metre at most; a never-rising level would lie higher on %d m, %.2f m at most\n", name, rises, n - 1, sum, most, raised, up);
        printf("R3 %s line water on the worn floor (0 m2): %.0f m2 of cut floor under the stored level, %.0f m2 of it dry before the cut\n", name, floor, film);
        printf("R3 %s line rock under the water: %s; under the file's own level, where it has one: most %.2f m (beside it)\n", name, under <= 0.10 ? "met" : "MISSED", underFile);
        const double e0 = s.river ? std::min(edge[0], edge[2]) : edge[0]; const int64_t s0 = s.river ? std::min(steps[0], steps[2]) : steps[0];
        printf("R3 %s line upright water edge (not worse than before the cut): before %.1f m with the file's water%s, after %.1f m: %s\n", name, edge[0], s.river ? TextFormat(", %.1f m with the one level", edge[2]) : "", edge[1], edge[1] <= e0 ? "met" : "MISSED");
        printf("R3 %s line steps between wet neighbours, over the fall + 0.10 m (not worse than before the cut): before %lld of %lld pairs (%.2f m over the fall at most) with the file's water%s, after %lld of %lld (%.2f m): %s\n", name, (long long)steps[0], (long long)pairs[0], worstStep[0],
               s.river ? TextFormat(", %lld of %lld (%.2f m) with the one level", (long long)steps[2], (long long)pairs[2], worstStep[2]) : "", (long long)steps[1], (long long)pairs[1], worstStep[1], steps[1] <= s0 ? "met" : "MISSED");
    }

    // The cross-section at each metre: what is wet from the middle outward, both sides, under a flat level
    {
        std::vector<double> ratio, carry[2], flood[2], rise; int outside = 0;
        for (int k = rv.first; k <= rv.last; ++k) {
            const Place& t = rv.line[k]; const WallLook::Way w[2] = { wl.way(k, 0), wl.way(k, 1) }; const double level = t.level / 1000.0, slope = t.fall / 1e6, asks = t.area / 1000.0; // m3/s: 1 per km2
            std::vector<double> z[2]; for (int q = 0; q < 2; ++q) for (int side = 0; side < 2; ++side) for (int c = side; c <= 80; ++c) { if (side == 0 && c == 0) z[q].clear(); z[q].push_back(WallLook::top(q ? after : before, w[side], c)); } // [0..80] left, then right from 1
            auto room = [&](int q, double at) { double sum = 0; for (int side = 0; side < 2; ++side) for (int c = side; c <= 80; ++c) { const double d = at - z[q][(size_t)(side ? 80 + c : c)]; if (d <= 0) { if (c > 8) break; continue; } sum += std::pow(d, 5.0 / 3) * 0.5; } return sum; };
            const double a = room(0, level), c = room(1, level);
            if (a > 0) { ratio.push_back(c / a); outside += c / a < 0.98 || c / a > 1.02; }
            for (int q = 0; q < 2; ++q) {
                carry[q].push_back((q ? c : a) * std::sqrt(slope) / 0.035 / std::max(1e-9, asks));
                double lo = level - 10, hi = level + 30; for (int i = 0; i < 40; ++i) { const double m = (lo + hi) / 2; (room(q, m) * std::sqrt(slope) / 0.035 < 10 * asks ? lo : hi) = m; }
                flood[q].push_back(hi - level);
            }
            rise.push_back(t.depth * 2.981 / 1000);
        }
        printf("R3 %s line room for the flow at the drawn level, after / before (0.98 to 1.02 every metre): least %.2f, middle %.2f, most %.2f; outside on %d of %zu m\n", name, Share(ratio, 0), Share(ratio, 0.5), Share(ratio, 1), outside, ratio.size());
        for (int q = 0; q < 2; ++q) printf("R3 %s line flow carried at the drawn level / area x 1 m3/s, %s: least %.2f, middle %.2f, most %.2f; flood (10 x) over the water %.2f / %.2f / %.2f m (the rule takes %.2f m)\n", name, q ? "after" : "before", Share(carry[q], 0), Share(carry[q], 0.5), Share(carry[q], 1), Share(flood[q], 0), Share(flood[q], 0.5), Share(flood[q], 1), Share(rise, 0.5));
    }

    // Jump along the river: per height, how far the face went back on ways 1 m apart
    {
        const int from = std::max(0, rv.first - s.runout - 5), to = std::min((int)rv.line.size() - 1, rv.last + s.runout + 5);
        for (int side = 0; side < 2; ++side) {
            int inside = 0, beyond = 0, apart = 0; double most = 0; std::string where, bars; std::map<int64_t, std::array<double, 2>> last; std::map<int64_t, uint8_t> was; std::set<int64_t> lastBar;
            const std::string nm = name; const int namedA = nm == "gorge" && !side ? 45 : nm == "bend" && side ? 5 : -1, namedB = nm == "gorge" ? 60 : 30; double named = 0; int namedAt = 0; // the two places of section 13, written before the run
            for (int k = from; k <= to; ++k) {
                const WallLook::Way w = wl.way(k, side); std::map<int64_t, std::array<double, 2>> now; std::map<int64_t, uint8_t> rock; std::set<int64_t> bar;
                for (int64_t Z = FloorDiv(rv.line[k].level, CELL) + 1; Z < FloorDiv(rv.line[k].level, CELL) + 61; ++Z) { // 30 m up at most
                    const double q0 = WallLook::first(before, w, Z, 160); if (q0 < 0) break;
                    const double q1 = WallLook::first(after, w, Z, 160); if (q1 < 0) continue;
                    if (q0 * 1000 / 2 <= rv.line[k].half * 100) { // it began in the channel (half its width; `half` is in dm). A bar: open again behind it before, and gone altogether now
                        bool open = false; for (int c = (int)std::ceil(q0); c <= q1 && !open; ++c) open = c > q0 && WallLook::mix(w, c, [&](int64_t X, int64_t Y) { return (double)before.dist(X, Y, Z); }) <= 0;
                        if (open) bar.insert(Z);
                    }
                    now[Z] = { q0 / 2, (q1 - q0) / 2 }; rock[Z] = gr.code(gr.column(WallLook::atX(w, std::ceil(q0)), WallLook::atY(w, std::ceil(q0))), Z * CELL);
                }
                bool jump = false, other = false, gone = false;
                for (const auto& [Z, v] : now) if (const auto it = last.find(Z); it != last.end() && std::abs(v[1] - it->second[1]) > 2.0) {
                    if (bar.count(Z) || lastBar.count(Z)) { gone = true; continue; }
                    if (const int at = k - rv.first; namedA >= 0 && at >= namedA && at <= namedB && std::abs(v[1] - it->second[1]) > named) { named = std::abs(v[1] - it->second[1]); namedAt = at; }
                    if (rock[Z] != was[Z] || std::abs(v[0] - it->second[0]) > 2.0) other = true; else { jump = true; most = std::max(most, std::abs(v[1] - it->second[1])); }
                }
                if (jump) { (site(k) ? inside : beyond)++; where += " " + std::to_string(k - rv.first); }
                apart += other && !jump; if (gone) bars += " " + std::to_string(k - rv.first);
                last = now; was = rock; lastBar = bar;
            }
            printf("R3 %s line jump along the river (0 places over 2.0 m), %s bank, metres %d to %d: %d inside the site, %d past its ends, %.1f m at most; listed apart (rock or old ground changes) %d; at metres:%s\n", name, side ? "right" : "left", from - rv.first, to - rv.first, inside, beyond, most, apart, where.c_str());
            printf("R3 %s jumps left out of that line because a bar in the channel is gone, %s bank, metres:%s\n", name, side ? "right" : "left", bars.c_str());
            if (namedA >= 0) printf("R3 %s line named place, %s bank, metres %d to %d (no jump over 2.0 m, whatever the rock): %s, most %.1f m at metre %d\n", name, side ? "right" : "left", namedA, namedB, named > 2 ? "MISSED" : "met", named, namedAt);
        }
    }

    // The upper edge, seen from above, every 0.25 m: the pictures' paint, with the loss as it is and averaged over 2 m
    {
        const Rays paint(after, { 0, 0, 1 }, { 0, 0, 0 });
        auto wetAt = [&](double x, double y) { return s.river ? after.level(std::lround(x * 2), std::lround(y * 2)) : gr.level((int64_t)(x * 1000), (int64_t)(y * 1000)); };
        // Written down before the new rule's run. A side of the edge is a real wall if the new surface within 1.15 m of its bare point (2 m at 60
        // degrees: the steep bank's own measure, rock3d_look.h) goes down 2 m or more from the green point; a roof's lip if one of the nine columns
        // round the bare or the green point has open air under its top rock. Everything else counts, so a cut step of 0.25 to 2 m is still a fault.
        auto roofed = [&](int64_t X, int64_t Y) { const size_t c = after.col(X, Y); if (!after.has[c / after.nx / 8 * (after.nx / 8) + c % after.nx / 8]) return false; int64_t z = after.zh; while (z > after.zl && !after.rock(X, Y, z)) --z; while (z > after.zl && after.rock(X, Y, z)) --z; for (; z > after.zl; --z) if (after.rock(X, Y, z)) return true; return false; };
        int64_t x0 = INT64_MAX, y0 = x0, x1 = INT64_MIN, y1 = x1;
        for (int k = rv.first; k <= rv.last; ++k) { x0 = std::min(x0, rv.line[k].p.x); x1 = std::max(x1, rv.line[k].p.x); y0 = std::min(y0, rv.line[k].p.y); y1 = std::max(y1, rv.line[k].p.y); }
        const double ox = x0 / 1000.0 - 42, oy = y0 / 1000.0 - 42; const int W = (int)((x1 - x0) / 250) + 337, H = (int)((y1 - y0) / 250) + 337; const size_t N = (size_t)W * H;
        std::vector<uint8_t> in(N), flat(N); std::vector<double> loss(N, 0), old(N, 0);
        for (int j = 0; j < H; ++j) for (int i = 0; i < W; ++i) {
            const size_t c = (size_t)j * W + i; const double x = ox + i * 0.25, y = oy + j * 0.25; const int k = after.near[after.col(std::lround(x * 2), std::lround(y * 2))];
            const double z = WallLook::surface(after, std::lround(x * 2), std::lround(y * 2)), g = WallLook::surface(before, std::lround(x * 2), std::lround(y * 2));
            in[c] = site(k) && std::hypot(rv.line[k].p.x / 1000.0 - x, rv.line[k].p.y / 1000.0 - y) <= 40 && !(wetAt(x, y) != bakedfile::kNoLevel && wetAt(x, y) / 1000.0 > z);
            loss[c] = g - z; old[c] = g;
            if (in[c]) flat[c] = paint.normal({ x, y, paint.bricks(x, y) ? after.top(std::lround(x * 2), std::lround(y * 2)) : paint.ground(x, y) })[2] > 0.72;
        }
        for (int mean = -1; mean < 2; ++mean) { // -1: before the cut
            std::vector<uint8_t> green(N);
            for (int j = 4; j + 4 < H; ++j) for (int i = 4; i + 4 < W; ++i) {
                const size_t c = (size_t)j * W + i; double v = loss[c];
                if (mean == 1) { v = 0; for (int q = -4; q <= 3; ++q) for (int p = -4; p <= 3; ++p) v += loss[c + (ptrdiff_t)q * W + p]; v /= 64; }
                green[c] = mean < 0 ? flat[c] : flat[c] && v < 0.2;
            }
            std::vector<int> part(N, -1); std::vector<int> size;
            for (size_t c = 0; c < N; ++c) if (in[c] && part[c] < 0) {
                std::vector<size_t> q{ c }; part[c] = (int)size.size();
                for (size_t i = 0; i < q.size(); ++i) for (ptrdiff_t d : { (ptrdiff_t)1, (ptrdiff_t)-1, (ptrdiff_t)W, -(ptrdiff_t)W }) { const size_t e = q[i] + d; if (e < N && in[e] && part[e] < 0 && green[e] == green[c]) { part[e] = part[c]; q.push_back(e); } }
                size.push_back((int)q.size());
            }
            std::vector<uint8_t> isEdge(N); double length = 0; std::vector<double> step; int wall = 0, lip = 0;
            for (size_t c = 0; c < N; ++c) if (in[c] && size[(size_t)part[c]] >= 16) for (ptrdiff_t d : { (ptrdiff_t)1, (ptrdiff_t)-1, (ptrdiff_t)W, -(ptrdiff_t)W }) {
                const size_t e = c + d; if (e >= N || !in[e] || size[(size_t)part[e]] < 16 || green[c] == green[e]) continue;
                // the upper edge: the green side lies higher, and the bare side lost something
                const size_t g = green[c] ? c : e, r = green[c] ? e : c; if (old[g] < old[r] || (mean >= 0 && loss[r] < 0.07)) continue;
                isEdge[c] = 1; if (!green[c]) continue;
                length += 0.25; if (mean < 0) continue;
                double least = 1e9; for (int q = -4; q <= 4; ++q) for (int p = -4; p <= 4; ++p) if (const size_t o = r + (ptrdiff_t)q * W + p; p * p + q * q <= 21 && o < N) least = std::min(least, old[o] - loss[o]);
                bool isLip = false; for (size_t o : { g, r }) { const int64_t X = std::lround((ox + (double)(o % W) * 0.25) * 2), Y = std::lround((oy + (double)(o / W) * 0.25) * 2); for (int q = -1; q <= 1; ++q) for (int p = -1; p <= 1; ++p) isLip = isLip || roofed(X + p, Y + q); }
                const bool isWall = old[g] - loss[g] - least >= 2; wall += isWall; lip += isLip && !isWall;
                if (!isWall && !isLip) step.push_back(std::abs(loss[r] - loss[g]));
            }
            std::vector<uint8_t> counted(size.size()); int flecks = 0;
            for (size_t c = 0; c < N; ++c) if (isEdge[c]) for (int q = -12; q <= 12; ++q) for (int p = -12; p <= 12; ++p) {
                if (p * p + q * q > 144) continue; const size_t e = c + (ptrdiff_t)q * W + p;
                if (e < N && in[e] && size[(size_t)part[e]] < 16 && !counted[(size_t)part[e]]) { counted[(size_t)part[e]] = 1; ++flecks; }
            }
            const char* what = mean < 0 ? "before the cut" : mean ? "after, loss averaged over 2 m" : "after, paint by the ground itself";
            printf("R3 %s loose flecks (figures only, the line is dropped), %s: %d patches under 1 m2 by %.0f m of edge = %.1f per 10 m\n", name, what, flecks, length, length ? flecks * 10 / length : 0.0);
            if (mean >= 0) printf("R3 %s %s in the ground at the edge (0.25 m), walls and roof lips left out, %s: middle %.2f, 95 %% %.2f, most %.2f m over %.0f m of edge, %d of %zu sides over: %s; left out %.0f m of %.0f (%.0f %%): walls %.0f m, lips %.0f m\n", name, mean ? "beside the line, step" : "line step", what, Share(step, 0.5), Share(step, 0.95), Share(step, 1), step.size() * 0.25, (int)std::count_if(step.begin(), step.end(), [](double v) { return v > 0.25; }), step.size(), step.empty() ? "nothing to read" : Share(step, 1) <= 0.25 ? "met" : "MISSED", (wall + lip) * 0.25, length, length ? (wall + lip) * 25 / length : 0.0, wall * 0.25, lip * 0.25);
        }
    }

    // Stripes: all worn ground from the water up, every 0.1 m along the way, less the shape the rule asks for there (Asked), less the mean of that
    // difference over 2 m; lined up by height over 10 m of river. Before the cut: the same ground less its own mean. A point more than one cell
    // (0.5 m) off is fallen rock, scree or a roof and no stripe: left out, and how many is printed. Its test, on the 12-31 state: MISSED on the
    // bend's left bank after the cut, met on it before; else the line is dropped and the pictures decide.
    for (int side = 0; side < 2; ++side) for (int q = 0; q < 2; ++q) {
        std::vector<double> rms; std::string row; int64_t read = 0, off = 0;
        for (int from = rv.first; from + 9 <= rv.last; from += 10) {
            std::map<int64_t, std::pair<double, int>> bins; std::map<int64_t, std::set<int>> ways;
            for (int k = from; k < from + 10; ++k) {
                const WallLook::Way w = wl.way(k, side); std::vector<double> a, z;
                for (int c = 0; c <= 420; ++c) { a.push_back(WallLook::top(before, w, c * 0.2)); z.push_back(WallLook::top(after, w, c * 0.2)); }
                const std::vector<double> ask = q ? Asked(after, k, side, w, a) : std::vector<double>(a.size(), 0); std::vector<double> v = q ? z : a, h = v; for (size_t i = 0; i < v.size(); ++i) v[i] -= ask[i];
                for (int c = 10; c + 10 < (int)v.size(); ++c) {
                    if (a[c] - z[c] <= 0.07 || z[c] < rv.line[k].level / 1000.0) continue;
                    double m = 0; for (int i = -10; i <= 10; ++i) m += v[c + i] * (std::abs(i) == 10 ? 0.5 : 1); m /= 20; double at2 = 0; for (int i = -10; i <= 10; ++i) at2 += h[c + i] * (std::abs(i) == 10 ? 0.5 : 1); at2 /= 20;
                    ++read; if (std::abs(v[c] - m) > 0.5) { ++off; continue; }
                    const int64_t at = (int64_t)std::floor(at2 * 10); bins[at].first += v[c] - m; ++bins[at].second; ways[at].insert(k);
                }
            }
            double sum = 0; int count = 0; for (const auto& [at, v] : bins) if (ways[at].size() >= 5) { const double r = v.first / v.second; sum += r * r; ++count; }
            if (count < 10) { row += " -"; continue; }
            rms.push_back(std::sqrt(sum / count)); row += TextFormat(" %.3f", rms.back());
        }
        int over = 0; for (double v : rms) over += v > 0.03;
        printf("R3 %s line stripes (0.03 m), %s bank, %s: %d of %zu stretches of 10 m over; middle %.3f, most %.3f m: %s; left out as fallen or roof %.0f %%; by stretch:%s\n", name, side ? "right" : "left", q ? "after the cut" : "the same ground before the cut", over, rms.size(), Share(rms, 0.5), Share(rms, 1), rms.empty() ? "nothing to read" : over ? "MISSED" : "met", read ? 100.0 * off / read : 0.0, row.c_str());
    }
}

} // namespace stack::rock3d

#endif // STACK_ROCK3D_COUNTS_H

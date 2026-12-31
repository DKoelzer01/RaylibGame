#ifndef STACK_MOVING_RIVER_H
#define STACK_MOVING_RIVER_H

// (#2516 new stack, board 12033 B) PROTOTYPE, off by default: stacksim --list thin --moving. One river that moves while the
// ground is worn down, in one box of `box` m at 10 m round a reach the finished stack left. It reads the stack's result and
// writes files of its own; no layer reads it, so every layer's output is as before.
//
// Per step: uplift; the river's levels, solved from its lower end up with the river kernel's cut formula; the sideways
// shift; cut-off necks; then the ground answers (channel bed, slides, creep, silt), and every tenth step the river kernel
// itself (SolveRivers) runs the side streams with the channel cells as outlets. No landform is drawn: floors, terraces,
// bluffs, bars and oxbows are what is left behind.
//
// The shift: Howard and Knutson 1984, "Sufficient conditions for river meandering: a simulation approach",
// doi 10.1029/WR020i011p01659, in the linear form that meanderpy (Apache-2.0, github.com/zsylvester/meanderpy) documents:
//   rate = -1.0 * R0 + 2.5 * sum(R0 upstream * G) / sum(G),  R0 = k * width * bend,  G = exp(-2 Cf distance / depth).
// Written anew here in integers. The factors for rock, bank height and fall are this file's own closures, not from a source.
// So are these, set by eye on two rivers: floods whose height varies through the run (each bar is built to the flood of its
// time: ridges and swales), the least bend radius, and the small push on the flow (a hash of the seed) that bends start from.
//
// Order: the line is stepped serially from old values; cells take the nearest piece of the line (ties: the lowest index);
// slides read old values only. Integers throughout, so threads and machine change nothing.
#include <chrono>
#include <cstdio>
#include <string>
#include "frame.h"
#include "layers_rivers.h"
#include "reaches.h"
#include "river_width.h"

namespace stack {

struct MovingSettings {
    int box = 5000;     // m
    int steps = 400;
    int cut = 1000;     // K dt of the whole run, permille, as the river layers' `cut`
    int uplift = 100;   // percent of the uplift field over the whole run
    int swing = 1000;   // widths a bend of radius = 1 width moves over the whole run in loose ground. Tuning value, chosen on five seeds:
                        // means of five runs each on 2024 and 3, for 2000, 1000, 700, 500: floor the river was on in the last eighth of the run
                        // 59 59 57 51 % and 46 17 25 15 %; middle half of the floor's heights within 1.1 1.1 1.1 1.0 and 2.9 4.2 5.1 4.4 m;
                        // cut-offs 28 20 14 10 and 4 2 0 0. On 2024 no value cures the one surface: the floor there is mostly young
    int friction = 15;  // Cf, permille
    int moves = 4;      // of the line in one step of the ground (each at most an eighth of a width)
    int carry = -1;     // RiverGrid::capRef of the side streams: -1, they drop nothing. With 25 they choked their own valleys, up to 17 m
    int even = 0;       // percent of a point's bend taken from each neighbour
    int wall = 600;     // permille: how fast a bank of the softest rock goes, against one of loose sediment
    int steep = 3;      // the power of (1100 - hardness) in that
    int bank = 400;     // percent of the depth the old width rule gave for this flow: a bank this much higher than the water goes at half the rate
    int flood = 1000;   // permille of the depth: how far the floods of wet and dry years lie from the mean one
    int silt = 16;      // of 1024 and step (of 400): what a flood lays down at the channel, of the gap to its level; halved per width
    int creep = 25;     // percent: creep of loose ground
    int radius = 150;   // percent of a width: no bend is tighter
    int push = 30;      // permille of width / radius: the hash's push on the flow, from which bends start
    int smooth = 2;     // 25 m nodes each way over which the first line is smoothed: only the grid's corners go, the bends erosion made stay
    int ends = 6;       // the same at the reach's two ends, with the river's nodes beyond them, as course10 draws the river there. The ends are held,
                        // so what way the line sets out in stays for the whole run: over `smooth` nodes, none beyond, that was the grid's. 0: as before
    int hills = 100;    // permille: ground beside the river that rises over a line this steep comes down with the bank (200 m out), and
                        // the river has to carry it off. So between high sides it mostly cuts down, and on open ground it wanders. 0: the bank alone
    int side = 1500;    // percent of the channel's depth: a hillside of this height halves the rate once more
    int grip = 3;       // the power of its height over `side` in that: with 1 a river still cleared rooms out of 60 m hills, and with 2 at 600
                        // low hills held it on a plain too
    int over = 7;       // times: ground beside the river that stands well over the highest floods is a wall and goes this many times slower, on
                        // top of `side`. The slowdown grows smoothly with the height over the floods, from none at their level; at a height of
                        // one channel depth over them half of it is there. 0: not so, as before it: ground of 10 to 40 m wore at a third of the
                        // speed of a low bank, and gentle rivers planed their valleys to 17 widths. 7 over 10 (board 13829): floors alike, and
                        // the river wanders more between walls of 30 to 60 m
    int lip = 1;        // 1: a waterfall stays where it is, and the river near it moves less; and no river moves out over ground that lies far
                        // below its bed. Without it seed 7's lip moved 40 m out over its old gorge, and the channel, which takes its bed from the
                        // line's level, filled the gorge by up to 41 m to stand on. 0: not so, as before it
    int keep = 1;       // 1: the reach keeps the height the stack gave it, as the hills beside it do: its bed rises by what the cut would take off
                        // the stack's own river there. The stack's rivers are not at rest: with the uplift alone (0) this run's cut, five
                        // times that of the 25 m layer, went on under a river held above it, up to 109 m deep
    int spells = 800;   // the joined stage: permille of the ground's rise that comes in quick spells, the rest evenly; 0: all evenly, as before.
                        // Tuning value, by eye, as are the numbers of kSpells
    int oxbow = 0;      // permille of what is left to fill, in 1/400 of the run: a bed the river left at one go fills by itself (wash, plants),
                        // flood or none, on top of what floods bring. 0: not so, as before. Off: its gain is not shown (notes, 2026-12-27-oxbows.md);
                        // tried with 4
    int check = 0;      // 1: run it again with another thread count and compare
    int64_t atX = 0, atY = 0; // m: the reach nearest to here; 0: the best one found
};

struct MovingRiver {
    static constexpr int64_t U = 1024;   // line positions: 1/1024 m
    static constexpr int kCell = 10;
    static constexpr int kFall = 200; // permille: a link of the 25 m river this steep is a fall. The steepest link of the reaches of seeds 42, 1234, 2024, 3 has 120
    struct Point { int64_t x, y; int32_t z; int32_t area; int32_t half = 0, asks = 0; int32_t rest = 0; }; // z: water, mm; area: 1000 m2; half its width now and the one its flow and fall ask for, 1/64 dm; with `keep`: what z leaves out, 1/1024 mm
    struct Loop { int step; int64_t x, y, length; };         // m
    MovingSettings s;
    uint64_t seed = 0; int threads = 1;
    int64_t i0 = 0, j0 = 0; int W = 0, D = 0; // cells
    std::vector<int32_t> h, sed, up, rain, col[kColumnFields], hard, first;
    std::vector<int32_t> nearD, nearZ, nearHalf, nearDeep, water, lake; // of the last drawing: dm to the line, its level, half width and depth
    std::vector<uint8_t> wetBefore, was; // under the channel in the last step; once under the channel
    std::vector<Point> line;
    std::vector<int32_t> owe, shut; // of a cell the channel was on: mm its bed still lies under the bank of that time; the step (from 1) the river left it at one go, 0: not so
    // A reach that ends in the sea: its end is where it meets the shore, wherever the river has moved to, at the sea's level (held at
    // the old mouth it stood at the bed's height, 0.2 to 1.3 m under the sea). It is no cure for the hairpin at the old mouth of seed
    // 1234: on the same ground that stayed with a free end. coast: 1 for the cells of that sea; empty: the end is held.
    bool mouth = false; std::vector<uint8_t> coast;
    std::vector<Loop> loops;
    int64_t width = 0, deep = 0, bears = 0, gap = 0, least = 0; // m (width of the middle at the reach's mean fall), its depth, mm; what `bank` and `side` count in, mm; 1/1024 m; least fall, mm per 1024 m
    int32_t topZ = 0;
    // For the joined stage (fine_erosion.h): the 25 m nodes of the reach; the nodes that are the river's to change (empty: all);
    // this step's rise of the ground, given out over riseCount steps of the river from riseFrom on.
    std::vector<std::pair<int64_t, int64_t>> chain;
    std::vector<uint8_t> mask; std::vector<int32_t> rise; int riseFrom = 0, riseCount = 1;
    // The joined stage's cap (FineSettings::cap): no ground gets higher than `top`, but where the river lays down silt, which
    // lifts `top` with it. `gave`: what the rises of this step came to, mm.
    int64_t ease = 0; std::vector<int32_t> top, gave; // ease: over the last so many mm the rise fades out
    static int64_t Eased(int64_t rise, int64_t room, int64_t ease) { return ease <= 0 || rise <= 0 ? rise : std::min(rise * std::clamp<int64_t>(room, 0, ease) / ease, std::max<int64_t>(0, room)); }
    int64_t under(size_t c, int64_t z) const { return top.empty() ? z : std::min<int64_t>(z, top[c]); }
    // Beside the river: one of the 8 neighbours is wet.
    bool beside(size_t c) const {
        const int x = (int)(c % W), y = (int)(c / W);
        for (int q = -1; q <= 1; ++q) for (int p = -1; p <= 1; ++p) {
            if (!p && !q) continue;
            const int xx = x + p, yy = y + q;
            if (xx >= 0 && yy >= 0 && xx < (int)W && yy < (int)D && wet((size_t)yy * W + xx)) return true;
        }
        return false;
    }
    // The wear floor, one for every place that takes ground off a dry cell beside the river: not worn under the lower of its height
    // before this update (`before`) and the river's level there (its own nearZ). Never raises: if it already stands under the level,
    // the floor is its own height.
    // The floor itself, shared with the closing sweeps: not under the lower of `before` and the river's level there.
    static int64_t wearFloor(int64_t before, int64_t nearZ, int64_t z) { return std::max<int64_t>(z, std::min<int64_t>(before, nearZ)); }
    int64_t floorBeside(size_t c, int64_t before, int64_t z) const { return wet(c) || !beside(c) ? z : wearFloor(before, nearZ[c], z); }

    // Each point's width goes towards what its flow and fall ask for (river_width.h), a twentieth of the run to get most of the way: banks
    // take time. The fall is that of the levels over 300 m each way, near ones counting more. So the width swings neither from point
    // to point nor from step to step, though the river changes its own fall.
    void widths(bool first) {
        const int n = (int)line.size();
        std::vector<int64_t> at(n, 0); for (int k = 1; k < n; ++k) at[k] = at[k - 1] + seg(k - 1); // 1/1024 m
        const int64_t far = 300 * U, lag = first ? 1 : std::max(1, s.steps / 20);
        for (int k = 0; k < n; ++k) {
            Point& p = line[k]; int64_t asks;
            if (RiverWidth()) {
                int64_t drop = 0, len = 0;
                auto add = [&](int q) { const int64_t w = (far - std::abs((at[q] + at[q + 1]) / 2 - at[k])) / U; if (w <= 0) return false; drop += w * (line[q].z - line[q + 1].z); len += w * (at[q + 1] - at[q]); return true; };
                for (int q = k; q + 1 < n && add(q); ++q) {}
                for (int q = k - 1; q >= 0 && add(q); --q) {}
                asks = 64 * RiverShape::Asks(p.area, std::max<int64_t>(0, drop) * 1000 * U / std::max<int64_t>(1, len));
            } else asks = 64 * RiverShape::OldHalf(p.area);
            p.asks = (int32_t)asks;
            const int64_t to = std::max<int64_t>(64 * RiverShape::kLeastHalf, asks);
            p.half = (int32_t)(first || !RiverWidth() || !p.half ? to : p.half + (to - p.half) / lag);
        }
    }
    static int64_t Depth(const Point& p) { return RiverWidth() ? RiverShape::Depth(p.half / 64, p.asks / 64) : RiverShape::OldDepth(p.half / 64); }
    static int64_t Bar(int64_t half) { return 300 + half; }        // mm a bar or floor is built above the water
    static int64_t Len(int64_t dx, int64_t dy) { return (int64_t)Isqrt((uint64_t)(dx * dx + dy * dy)); }
    std::vector<Column> rock; // per point of the line, where the grids are gone (WorkedReach); empty: read them
    Column column(size_t c) const { Column k; k = { col[0][c], col[1][c], col[2][c], col[3][c], col[4][c], col[5][c], col[6][c] }; return k; }
    int64_t cellAt(int64_t x, int64_t y) const { // of a place in 1/1024 m; -1 outside
        const int64_t i = FloorDiv(x + U * kCell / 2, U * kCell) - i0, j = FloorDiv(y + U * kCell / 2, U * kCell) - j0;
        return i < 0 || j < 0 || i >= W || j >= D ? -1 : j * W + i;
    }

    struct Try { int64_t v, x, y, fall; int32_t lo, hi; int64_t rise; int32_t area; };
    std::vector<Try> tries; // the best reach round each place
    // The joined stage's reach, whole, from the river's record (reaches.h): the one nearest to the place named; none named: the best
    // to look at, else the largest. The place only chooses; nothing of the reach follows from it. i0, W: a box round its middle.
    bool find(const Result& r) {
        const Field &A = r.fields.at("rivers25.area"), &dn = r.fields.at("rivers25.down"), &L = r.fields.at("rivers25.lake"), &H = r.fields.at("rivers25.height");
        const Lakes lakes = Lakes::Of(dn, L, H); const std::vector<Reach> all = Reaches(A, dn, H, lakes);
        auto x = [&](int32_t k) { return (A.i0 + k % A.w) * 25; }; auto y = [&](int32_t k) { return (A.j0 + k / A.w) * 25; };
        const Reach *best = nullptr, *largest = nullptr; int64_t most = INT64_MIN;
        for (const Reach& a : all) {
            if (!a.moves()) continue;
            largest = &a; // they come by size
            if (s.atX || s.atY) { for (int32_t k : a.nodes) { const int64_t v = -(std::abs(x(k) - s.atX) + std::abs(y(k) - s.atY)); if (v > most) { most = v; best = &a; } } continue; }
            for (size_t q = 0; q + 80 < a.nodes.size(); q += 10) { // 80 links from here: gentle, and as different rocks as can be had
                int32_t lo = 2000, hi = 0;
                for (size_t p = q; p < q + 80; p += 5) {
                    const int32_t k = a.nodes[p]; Column c; int32_t* f = &c.bed; for (int n = 0; n < kColumnFields; ++n) f[n] = r.at(kColumnName[n]).spline(x(k), y(k));
                    const int32_t rock = RockHard(c, H.v[k] + 10000, 100); lo = std::min(lo, rock); hi = std::max(hi, rock);
                }
                const int32_t from = a.nodes[q], mid = a.nodes[q + 40], to = a.nodes[q + 80]; if (H.v[to] <= 2000) continue;
                const int64_t fall = std::max<int64_t>(0, (int64_t)H.v[from] - H.v[to]) / (80 * 30), rise = r.at("uplift").spline(x(mid), y(mid)) / 1000; // permille; m
                const int64_t v = (hi - lo) - 150 * std::max<int64_t>(0, fall - 5) - 30 * std::max<int64_t>(0, 12 - rise) + std::min<int64_t>(A.v[from] / 1000, 100);
                if (v > most) { most = v; best = &a; }
            }
        }
        if (!best) best = largest;
        if (!best) return false;
        if (!on(r, *best, lakes)) return false;
        const int32_t mid = best->nodes[best->nodes.size() / 2]; W = D = s.box / kCell + 1; i0 = FloorDiv(x(mid) - s.box / 2, kCell); j0 = FloorDiv(y(mid) - s.box / 2, kCell);
        printf("river: %zu reaches; the one from %lld %lld to %lld %lld m, %zu nodes, %.0f to %.0f km2, ends: %s, %s\n", all.size(), (long long)x(best->nodes[0]), (long long)y(best->nodes[0]), (long long)x(best->nodes.back()), (long long)y(best->nodes.back()),
               best->nodes.size(), A.v[best->nodes[0]] / 1000.0, best->area / 1000.0, best->head, best->tail);
        return true;
    }
    // Lays the line of one reach. A lake at an end: the lake's one level. Cut off at a bigger reach's piece: the level the stack's own
    // river has at that node, which is what the bigger reach's side river goes on from.
    int32_t headZ = INT32_MIN, tailZ = INT32_MIN; // mm; INT32_MIN: the end stands at the river's own bed
    bool on(const Result& r, const Reach& a, const Lakes& lakes) {
        const Field &A = r.fields.at("rivers25.area"), &S = r.fields.at("slopes10.height"); chain.clear(); line.clear();
        for (int32_t k : a.nodes) {
            const int64_t x = (A.i0 + k % A.w) * 25, y = (A.j0 + k / A.w) * 25, i = FloorDiv(x + 5, kCell), j = FloorDiv(y + 5, kCell);
            if (i < S.i0 || j < S.j0 || i >= S.i0 + S.w || j >= S.j0 + S.h) { printf("river: the reach leaves the ground built at %lld %lld m\n", (long long)x, (long long)y); return false; }
            chain.push_back({ A.i0 + k % A.w, A.j0 + k / A.w });
        }
        headZ = a.headLake >= 0 ? lakes.level[a.headLake] : INT32_MIN; tailZ = a.tailLake >= 0 ? lakes.level[a.tailLake] : INT32_MIN;
        if (a.cut) tailZ = Drawn(r, chain.back());
        lay(r, { A.i0 * 25 - 1, A.j0 * 25 - 1, (A.i0 + A.w) * 25, (A.j0 + A.h) * 25 });
        findPlaces();
        return true;
    }
    // The water level course10 drew nearest to a 25 m node, within 100 m (its channel winds beside the record's nodes; of equally near
    // ones the first by row), mm; INT32_MIN: none.
    static int32_t Drawn(const Result& r, std::pair<int64_t, int64_t> n) {
        const Field &Wa = r.fields.at("course10.water"), &H = r.fields.at("course10.height"), &De = r.fields.at("course10.deep");
        const int64_t i = FloorDiv(n.first * 25 + 5, kCell), j = FloorDiv(n.second * 25 + 5, kCell); int64_t best = 101; int32_t z = INT32_MIN;
        for (int64_t y = -10; y <= 10; ++y) for (int64_t x = -10; x <= 10; ++x) if (const int64_t d = x * x + y * y; d < best && Wa.at(i + x, j + y) < 0) { best = d; z = H.at(i + x, j + y) + De.at(i + x, j + y); }
        return z;
    }
    // The prototype's reach (--moving): the river through a box, from where it comes in to where it goes out. False: none fits.
    bool findInBox(const Result& r, const Box& area) {
        const Field &A = r.fields.at("rivers25.area"), &dn = r.fields.at("rivers25.down"), &H = r.fields.at("slopes10.height"), &L = r.fields.at("rivers25.lake");
        const int64_t pc = 25, b2 = s.box / 2 / pc;
        auto next = [&](int64_t& i, int64_t& j) { const int32_t d = dn.at(i, j); if (d < 0) return false; i += d % 3 - 1; j += d / 3 - 1; return true; };
        auto height = [&](int64_t i, int64_t j) { return H.at(FloorDiv(i * pc + 5, 10), FloorDiv(j * pc + 5, 10)); };
        std::vector<Column> cols;
        auto columnAt = [&](int64_t x, int64_t y) { Column k; int32_t* f = &k.bed; for (int q = 0; q < kColumnFields; ++q) f[q] = r.at(kColumnName[q]).spline(x, y); return k; };
        int64_t best = INT64_MIN, bi = 0, bj = 0;
        const int64_t I0 = area.x0 / pc + b2, I1 = area.x1 / pc - b2, J0 = area.y0 / pc + b2, J1 = area.y1 / pc - b2;
        for (int64_t j = J0; j <= J1; j += 1)
            for (int64_t i = I0; i <= I1; i += 1) {
                if (A.at(i, j) < 20000 || A.at(i, j) > 250000 || dn.at(i, j) < 0) continue;
                if (s.atX || s.atY) {
                    const int64_t v = -(std::abs(i * pc - s.atX) + std::abs(j * pc - s.atY));
                    if (v > best) { best = v; bi = i; bj = j; }
                    continue;
                }
                if ((i + 3 * j) % 11) continue;
                // 80 links down from here: gentle, no lake, and as different rocks as can be had
                int64_t x = i, y = j; int32_t lo = 2000, hi = 0; bool good = true;
                const int32_t z0 = height(i, j);
                for (int k = 0; k < 80 && good; ++k) {
                    if (k % 5 == 0) { const int32_t q = RockHard(columnAt(x * pc, y * pc), height(x, y) + 10000, 100); lo = std::min(lo, q); hi = std::max(hi, q); }
                    good = L.at(x, y) < 1000 && next(x, y) && x > I0 - b2 + 40 && y > J0 - b2 + 40 && x < I1 + b2 - 40 && y < J1 + b2 - 40;
                }
                if (!good || height(x, y) <= 2000) continue;
                const int64_t fall = std::max<int64_t>(0, (int64_t)z0 - height(x, y)) / (80 * 30); // permille
                int64_t mx = i, my = j; for (int k = 0; k < 40; ++k) next(mx, my);
                const int64_t rise = r.at("uplift").spline(mx * pc, my * pc) / 1000;
                const int64_t v = (hi - lo) - 150 * std::max<int64_t>(0, fall - 5) - 30 * std::max<int64_t>(0, 12 - rise) + std::min<int64_t>(A.at(i, j) / 1000, 100);
                if (v > best) { best = v; bi = mx; bj = my; }
                Try* near = nullptr;
                for (Try& q : tries) if (std::abs(q.x - mx * pc) + std::abs(q.y - my * pc) < 3000) near = &q;
                const Try mine{ v, mx * pc, my * pc, fall, lo, hi, rise, A.at(i, j) };
                if (!near) tries.push_back(mine); else if (v > near->v) *near = mine;
            }
        if (best == INT64_MIN) return false;
        std::sort(tries.begin(), tries.end(), [](const Try& a, const Try& b) { return a.v != b.v ? a.v > b.v : a.x != b.x ? a.x < b.x : a.y < b.y; });
        bi = std::clamp(bi, I0, I1); bj = std::clamp(bj, J0, J1);
        i0 = FloorDiv((bi - b2) * pc, kCell); j0 = FloorDiv((bj - b2) * pc, kCell); W = D = s.box / kCell + 1;
        // the chain through the box: up from the middle by the largest river in, then down
        const int64_t edge = 4; // 25 m nodes kept from the box's edge
        auto in = [&](int64_t i, int64_t j) { return i > bi - b2 + edge && j > bj - b2 + edge && i < bi + b2 - edge && j < bj + b2 - edge; };
        // the river node nearest to the box's middle
        int64_t ci = bi, cj = bj, near = INT64_MAX;
        for (int64_t j = bj - 20; j <= bj + 20; ++j)
            for (int64_t i = bi - 20; i <= bi + 20; ++i) {
                const int64_t d = (i - bi) * (i - bi) + (j - bj) * (j - bj);
                if (A.at(i, j) >= 20000 && dn.at(i, j) >= 0 && d < near) { near = d; ci = i; cj = j; }
            }
        if (near == INT64_MAX) return false;
        chain.assign(1, { ci, cj });
        for (int guard = 0; guard < 2000; ++guard) {
            const auto [x, y] = chain.back();
            int64_t ux = 0, uy = 0; int32_t top = 0;
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    int64_t a = x + dx, b = y + dy; const int64_t sa = a, sb = b;
                    if ((dx || dy) && A.at(a, b) > top && next(a, b) && a == x && b == y) { top = A.at(sa, sb); ux = sa; uy = sb; }
                }
            if (top < 10000 || !in(ux, uy)) break;
            chain.push_back({ ux, uy });
        }
        std::reverse(chain.begin(), chain.end());
        for (int64_t x = ci, y = cj; next(x, y) && in(x, y) && chain.size() < 4000;) chain.push_back({ x, y });
        if (chain.size() < 60) return false;
        lay(r, area);
        return true;
    }
    // The line along `chain`: its places, levels and widths; the river's way beyond its two ends is read inside `area` only.
    void lay(const Result& r, const Box& area) {
        const Field &A = r.fields.at("rivers25.area"), &dn = r.fields.at("rivers25.down"), &H = r.fields.at("slopes10.height");
        const int64_t pc = 25; const int n = (int)chain.size();
        auto next = [&](int64_t& i, int64_t& j) { const int32_t d = dn.at(i, j); if (d < 0) return false; i += d % 3 - 1; j += d / 3 - 1; return true; };
        auto height = [&](int64_t i, int64_t j) { return H.at(FloorDiv(i * pc + 5, 10), FloorDiv(j * pc + 5, 10)); };
        // the line of the 25 m erosion itself, with no noise and no waves; its level over 6 nodes each way, as course10, but never
        // across a fall (a link of kFall and more): over 150 m each way the 92 m fall of seed 7, 95 m of way, came to 216 m
        std::vector<uint8_t> fallen(n, 0);
        for (int k = 0; k + 1 < n; ++k) {
            const auto [x, y] = chain[k]; const auto [u, v] = chain[k + 1];
            fallen[k] = (int64_t)height(x, y) - height(u, v) > kFall * Len((u - x) * pc, (v - y) * pc);
        }
        std::vector<std::pair<int64_t, int64_t>> way0(chain); int before = 0; // the chain and the river's nodes beyond its ends
        auto inside = [&](int64_t x, int64_t y) { return x * pc > area.x0 && y * pc > area.y0 && x * pc < area.x1 && y * pc < area.y1; };
        for (; before < s.ends; ++before) {
            const auto [x, y] = way0.front(); int32_t top = 0; std::pair<int64_t, int64_t> from{};
            for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                int64_t a = x + dx, b = y + dy; const int64_t sa = a, sb = b;
                if ((dx || dy) && inside(a, b) && A.at(a, b) > top && next(a, b) && a == x && b == y) { top = A.at(sa, sb); from = { sa, sb }; }
            }
            if (!top) break;
            way0.insert(way0.begin(), from);
        }
        for (int q = 0; q < s.ends; ++q) { auto [x, y] = way0.back(); if (!next(x, y) || !inside(x, y)) break; way0.push_back({ x, y }); }
        std::vector<Point> raw(n);
        for (int k = 0; k < n; ++k) {
            int R = std::min({ 6, k, n - 1 - k });
            for (int q = 1; q <= R; ++q) if (fallen[k - q] || fallen[k + q - 1]) R = q - 1; // as far one way as the other
            int64_t sx = 0, sy = 0, sz = 0, sw = 0;
            for (int q = -R; q <= R; ++q) { const int64_t w = R + 1 - std::abs(q); const auto [x, y] = chain[k + q]; sz += (int64_t)height(x, y) * w; sw += w; }
            const int R2 = std::min({ std::max(s.smooth, std::min(s.ends, 2 * s.ends - std::min(k, n - 1 - k))), k + before, (int)way0.size() - 1 - before - k }); int64_t sv = 0;
            for (int q = -R2; q <= R2; ++q) { const int64_t w = R2 + 1 - std::abs(q); const auto [x, y] = way0[before + k + q]; sx += x * pc * U * w; sy += y * pc * U * w; sv += w; }
            raw[k] = { FloorDiv(sx, sv), FloorDiv(sy, sv), (int32_t)FloorDiv(sz, sw), A.at(chain[k].first, chain[k].second) };
            if (k) raw[k].area = std::max(raw[k].area, raw[k - 1].area);
        }
        if (headZ != INT32_MIN) raw[0].z = headZ;
        if (tailZ != INT32_MIN) raw[n - 1].z = tailZ;
        int64_t total = 0;
        for (int k = 1; k < n; ++k) total += Len(raw[k].x - raw[k - 1].x, raw[k].y - raw[k - 1].y);
        const int64_t asks = RiverShape::Asks(raw[n / 2].area, std::max<int64_t>(0, (int64_t)raw[0].z - raw[n - 1].z) * 1000 / std::max<int64_t>(1, total / U));
        const int64_t half = RiverWidth() ? RiverShape::Half(asks) : RiverShape::OldHalf(raw[n / 2].area);
        width = half / 5; deep = RiverWidth() ? RiverShape::Depth(half, asks) : RiverShape::OldDepth(width * 5);
        bears = RiverShape::OldDepth(RiverShape::OldHalf(raw[n / 2].area) / 5 * 5); // what it can carry off goes with its flow, not with how wide that flow runs
        gap = width * U / 2;
        least = std::clamp<int64_t>((int64_t)(raw[0].z - raw[n - 1].z) * U / std::max<int64_t>(1, total / U) / 4, 20, 512); // a quarter of the mean fall, at most 0.5 permille
        line.push_back(raw[0]);
        int64_t left = gap;
        for (int k = 1; k < n; ++k) {
            const Point &a = raw[k - 1], &b = raw[k];
            const int64_t len = std::max<int64_t>(1, Len(b.x - a.x, b.y - a.y));
            int64_t at = left;
            for (; at <= len; at += gap)
                line.push_back({ a.x + (b.x - a.x) * at / len, a.y + (b.y - a.y) * at / len, (int32_t)(a.z + (int64_t)(b.z - a.z) * at / len), (int32_t)(a.area + (int64_t)(b.area - a.area) * at / len) });
            left = at - len;
        }
        mouth = dn.at(chain.back().first, chain.back().second) < 0 && height(chain.back().first, chain.back().second) <= 0;
        if (mouth) line.back().z = 0; // the sea's level, not its bed
        if (tailZ != INT32_MIN) line.back().z = tailZ;
        if (headZ != INT32_MIN) for (int k = 1; k + 1 < (int)line.size(); ++k) line[k].z = (int32_t)std::min<int64_t>(line[k].z, line[k - 1].z - fall(k - 1));
        for (int k = (int)line.size() - 2; k >= 0; --k) line[k].z = (int32_t)std::max<int64_t>(line[k].z, line[k + 1].z + fall(k));
        topZ = line[0].z; widths(true);
    }
    int64_t seg(int k) const { return std::max<int64_t>(U, Len(line[k + 1].x - line[k].x, line[k + 1].y - line[k].y)); }
    int64_t fall(int k) const { return std::max<int64_t>(1, seg(k) * least / (U * U)); } // least fall of piece k, mm

    bool load(const Result& r, const Config& cfg) {
        seed = cfg.seed; threads = cfg.threads;
        if (!findInBox(r, cfg.area)) return false;
        const size_t N = (size_t)W * D;
        for (auto* v : { &h, &sed, &up, &rain, &hard, &nearD, &nearZ, &nearHalf, &nearDeep, &water, &lake }) v->assign(N, 0);
        for (auto& v : col) v.assign(N, 0);
        was.assign(N, 0); wetBefore.assign(N, 0); owe.assign(N, 0); shut.assign(N, 0);
        const Field &H = r.fields.at("slopes10.height"), &Up = r.at("uplift"), &Ra = r.at("rain");
        ParallelCells(N, threads, [&](size_t c) {
            const int64_t x = (i0 + (int64_t)(c % W)) * kCell, y = (j0 + (int64_t)(c / W)) * kCell;
            h[c] = H.at(i0 + (int64_t)(c % W), j0 + (int64_t)(c / W)); up[c] = Up.spline(x, y); rain[c] = Ra.spline(x, y);
            for (int k = 0; k < kColumnFields; ++k) col[k][c] = r.at(kColumnName[k]).spline(x, y);
        });
        first = h;
        const Field &A = r.fields.at("rivers25.area"), &dn = r.fields.at("rivers25.down");
        // rivers that come in over the box's edge, 0.3 km2 and more, other than this one
        const int64_t a0 = FloorDiv(i0 * kCell, 25) + 2, b0 = FloorDiv(j0 * kCell, 25) + 2, a1 = FloorDiv((i0 + W) * kCell, 25) - 2, b1 = FloorDiv((j0 + D) * kCell, 25) - 2;
        for (int64_t j = b0 - 1; j <= b1 + 1; ++j)
            for (int64_t i = a0 - 1; i <= a1 + 1; ++i) {
                if (i >= a0 && i <= a1 && j >= b0 && j <= b1) continue;
                const int32_t d = dn.at(i, j); if (d < 0 || A.at(i, j) < 300) continue;
                const int64_t x = i + d % 3 - 1, y = j + d / 3 - 1;
                if (x < a0 || x > a1 || y < b0 || y > b1) continue;
                if (A.at(i, j) >= line[0].area / 2 && Len(x * 25 - line[0].x / U, y * 25 - line[0].y / U) < 400) continue;
                const int64_t c = cellAt(x * 25 * U, y * 25 * U);
                if (c >= 0) inflow.push_back({ (int32_t)c, (int64_t)A.at(i, j) * 1000, 0 });
            }
        return true;
    }
    std::vector<Inflow> inflow;

    int64_t reach() const { return std::max<int64_t>(150, 5 * width) * 10; } // dm: half the strip's width
    // Distance of every cell near the line to it (dm), and the level and half width there.
    void draw() {
        const int64_t reach = this->reach();
        std::fill(nearD.begin(), nearD.end(), INT32_MAX);
        for (int k = 0; k + 1 < (int)line.size(); ++k) {
            const Point &a = line[k], &b = line[k + 1];
            const int64_t ax = a.x * 10 / U, ay = a.y * 10 / U, vx = b.x * 10 / U - ax, vy = b.y * 10 / U - ay, len2 = std::max<int64_t>(1, vx * vx + vy * vy);
            const int64_t C = kCell * 10, dA = Depth(a), dB = Depth(b);
            const int64_t x1 = std::max<int64_t>(0, FloorDiv(std::min(ax, ax + vx) - reach, C) - i0), x2 = std::min<int64_t>(W - 1, FloorDiv(std::max(ax, ax + vx) + reach, C) + 1 - i0);
            const int64_t y1 = std::max<int64_t>(0, FloorDiv(std::min(ay, ay + vy) - reach, C) - j0), y2 = std::min<int64_t>(D - 1, FloorDiv(std::max(ay, ay + vy) + reach, C) + 1 - j0);
            for (int64_t y = y1; y <= y2; ++y)
                for (int64_t x = x1; x <= x2; ++x) {
                    const int64_t px = (i0 + x) * C - ax, py = (j0 + y) * C - ay, u = std::clamp<int64_t>(px * vx + py * vy, 0, len2);
                    const int64_t qx = px - vx * u / len2, qy = py - vy * u / len2, d2 = qx * qx + qy * qy;
                    if (d2 > reach * reach) continue;
                    const size_t c = (size_t)(y * W + x); const int32_t d = (int32_t)Root40(d2);
                    if (d < nearD[c]) { nearD[c] = d; nearZ[c] = (int32_t)(a.z + (int64_t)(b.z - a.z) * u / len2); nearHalf[c] = RiverWidth() ? (int32_t)((a.half + (int64_t)(b.half - a.half) * u / len2) / 64) : a.half / 64; nearDeep[c] = (int32_t)(RiverWidth() ? dA + (dB - dA) * u / len2 : dA); }
                }
        }
    }
    bool wet(size_t c) const { return nearD[c] != INT32_MAX && nearD[c] < nearHalf[c]; }
    // How far the floods of these years stand over the water, mm: the mean one at Bar, wet and dry spells of a 1/30 and a 1/100 of the run.
    int64_t floodTop(int64_t half, int64_t depth) const {
        const int64_t at = (int64_t)step * 12000 / s.steps;
        const int64_t n = ((int64_t)Noise(at, 0, 400, seed + 31) * 2 + Noise(at, 0, 120, seed + 32)) / 3; // +-32768
        return Bar(half) + depth * s.flood / 1000 * n / 32768;
    }
    // The channel's bed, and silt on ground below flood level: quick at the channel, slow far from it (exp by halves).
    void channel(bool silt) {
        ParallelCells(h.size(), threads, [&](size_t c) {
            if (!mask.empty() && !mask[c]) return;
            // left at one go: not under the channel any more, and too far from it for the bar that follows a river moving over
            if (silt && wetBefore[c] && !shut[c] && (nearD[c] == INT32_MAX || nearD[c] >= 3 * nearHalf[c])) shut[c] = step + 1;
            auto fill = [&](int64_t most) { // a left bed's own filling, never past `most`
                if (!silt || !s.oxbow || !shut[c] || owe[c] <= 0) return;
                const int64_t add = std::min({ (int64_t)owe[c], std::max<int64_t>(0, most), std::max<int64_t>(1, (int64_t)owe[c] * s.oxbow * 400 / (s.steps * 1000)) });
                h[c] += (int32_t)add; sed[c] += (int32_t)add; owe[c] -= (int32_t)add; if (!this->top.empty()) this->top[c] = std::max(this->top[c], h[c]);
            };
            if (nearD[c] == INT32_MAX) { fill(INT32_MAX); return; } // beyond the floods
            const int64_t half = nearHalf[c], depth = nearDeep[c], d = nearD[c], z = nearZ[c];
            if (d < half) {
                const int64_t bed = z - depth * (half * half - d * d) / (half * half);
                const int64_t ch = bed - h[c];
                sed[c] = (int32_t)std::max<int64_t>(0, sed[c] + ch); h[c] = (int32_t)bed; was[c] = 1; wetBefore[c] = 1; shut[c] = 0; owe[c] = (int32_t)std::max<int64_t>(0, z + Bar(half) - bed); if (!this->top.empty()) this->top[c] = std::max(this->top[c], h[c]);
                return;
            }
            const int64_t top = z + std::max<int64_t>(floodTop(half, depth), 200); // a dry year builds a lower bank, never one under the water
            const bool off = wetBefore[c]; // the channel moved off it in this step
            if (silt) wetBefore[c] = 0;
            if (!silt || h[c] >= top) return;
            const int64_t before = h[c];
            const int64_t away = (d - half) / (2 * half); // each further width halves what a flood lays down: banks rise, old beds far off stay
            // it fades to nothing at the strip's edge, so the edge leaves no ledge
            const int64_t rate = std::max<int64_t>(1024, ((int64_t)s.silt * 1024) >> std::min<int64_t>(away, 12)) * std::max<int64_t>(0, reach() - d) / reach();
            // the inner bank builds up as fast as the river leaves it, to the floods of its time: wet years leave a ridge, dry ones a swale
            const int64_t add = off && d < 3 * half ? top - h[c] : std::min<int64_t>(top - h[c], (top - h[c]) * rate * 400 / s.steps / (1024 * 1024));
            h[c] += (int32_t)add; sed[c] += (int32_t)add; if (!this->top.empty()) this->top[c] = std::max(this->top[c], h[c]);
            owe[c] = (int32_t)std::max<int64_t>(0, owe[c] - (h[c] - before));
            fill(top - h[c]);
        });
    }

    // The cut's f of piece k in one step, 1/65536.
    int64_t power(int k) const {
        const Point& p = line[k]; const int64_t rock = RockHard(column(std::max<int64_t>(0, cellAt(p.x, p.y))), p.z, 25);
        return (int64_t)s.cut * (int64_t)Isqrt((uint64_t)p.area * 1000) * (1300 - rock) / 1000 * 65536 / s.steps * U / (1000 * seg(k));
    }
    // `keep`: the rise with which the line stays as the stack left it: f times the fall of each piece. Kept as sums of rise times length
    // from the upper end down, by the share of the way (1/65536), so that a step of the stack's river (a mouth, a waterfall) keeps its
    // height however the line stretches there; carried along by the points, the step at the mouth of seed 3 grew from 0.3 to 4 m.
    std::vector<int64_t> way, work;
    // The share is counted between places of a whole reach's first line (find): one each kApart widths, about a bend's length, and
    // the top and foot of each waterfall. By the share of the whole way, bends that grew in seed 3's flat lower half slid the levels
    // of its steep upper 4 km downstream, up to 30 m over their valley, and seed 7's fall slid off its hard bed, 92 m in 95 m came
    // to 21 m in 100 m. A stretch that grows now spreads its own fall, and no other moves. None in --moving.
    static constexpr int kApart = 12;
    struct Held { int64_t x, y, share; };
    std::vector<Held> places;
    struct Fall { int64_t x0, y0, x1, y1; }; std::vector<Fall> falls; // top and foot of each waterfall of the first line, 1/1024 m
    void findPlaces() {
        places.clear(); falls.clear(); const int n = (int)line.size(); int64_t since = 0;
        for (int k = 0; k + 1 < n; ++k) {
            auto steep = [&](int q) { return q + 1 < n && (int64_t)line[q].z - line[q + 1].z > kFall * seg(q) / U; };
            const bool top = steep(k);
            if (top || since >= kApart * width * U) { places.push_back({ line[k].x, line[k].y, 0 }); since = 0; }
            if (top) { const Point a = line[k]; while (steep(k)) ++k; places.push_back({ line[k].x, line[k].y, 0 }); falls.push_back({ a.x, a.y, line[k].x, line[k].y }); }
            since += seg(k);
        }
    }
    // The line's point for each place: each further down than the one before, with the least sum of squared distances of all such
    // choices. So the order comes from the choice itself, and one bend that swings back past a place cannot shift those below it.
    // Empty: no places, or fewer points than places.
    std::vector<int> atPlaces() const {
        const int n = (int)line.size(), m = (int)places.size(); if (!m || n - 2 < m) return {};
        std::vector<uint8_t> here((size_t)m * n, 0); std::vector<int64_t> sum(n, 0), next(n); // sum[k]: the least for the places so far, all at points up to k
        for (int j = 0; j < m; ++j) {
            std::fill(next.begin(), next.end(), INT64_MAX);
            for (int k = j + 1; k + 1 < n; ++k) {
                const int64_t dx = (line[k].x - places[j].x) / U, dy = (line[k].y - places[j].y) / U, d = sum[k - 1] + dx * dx + dy * dy; // m2
                if (d < next[k - 1]) { next[k] = d; here[(size_t)j * n + k] = 1; } else next[k] = next[k - 1];
            }
            sum.swap(next);
        }
        std::vector<int> v(m); int k = n - 2;
        for (int j = m - 1; j >= 0; --j) { while (!here[(size_t)j * n + k]) --k; v[j] = k--; }
        return v;
    }
    // The levels a river at rest has, where each piece falls so that the cut takes just what rises: the least fall and a share of all the
    // rest between the two ends. A river that comes into softer or harder rock so gets another fall there, and both its ends stay on the
    // stack's river. The levels go there over a twentieth of the run, as the widths do. Following the cut step by step instead, a river
    // that had met other rock was still metres off at the end of the run, for a change needs about the whole run to go up the reach.
    void keepUp() {
        const int n = (int)line.size(); std::vector<int64_t> f(n, 0), at(n, 0), up(n, 0);
        for (int k = 0; k + 1 < n; ++k) { f[k] = std::max<int64_t>(1, power(k)); at[k + 1] = at[k] + seg(k); }
        const int64_t total = at[n - 1]; for (int k = 1; k < n; ++k) at[k] = at[k] * 65536 / total;
        const std::vector<int> held = atPlaces();
        if (work.empty()) { if (held.empty()) places.clear(); for (size_t j = 0; j < held.size(); ++j) places[j].share = at[held[j]]; }
        else if (!held.empty()) {
            const std::vector<int64_t> now(at); int from = 0; int64_t base = 0;
            auto span = [&](int to, int64_t share) { for (int k = from + 1; k <= to; ++k) at[k] = base + (now[k] - now[from]) * (share - base) / std::max<int64_t>(1, now[to] - now[from]); from = to; base = share; };
            for (size_t j = 0; j < held.size(); ++j) span(held[j], places[j].share);
            span(n - 1, 65536);
        }
        if (work.empty()) {
            way = at; work.assign(n, 0);
            for (int k = 0; k + 1 < n; ++k) work[k + 1] = work[k] + f[k] * std::max<int64_t>(0, line[k].z - line[k + 1].z) / 64 * seg(k); // 1024 / 65536
        }
        size_t q = 0;
        auto sum = [&](int64_t share) { while (q + 2 < way.size() && way[q + 1] < share) ++q; return work[q] + (work[q + 1] - work[q]) * std::clamp<int64_t>(share - way[q], 0, way[q + 1] - way[q]) / std::max<int64_t>(1, way[q + 1] - way[q]); };
        int64_t last = 0; for (int k = 0; k + 1 < n; ++k) { const int64_t to = sum(at[k + 1]); up[k] = (to - last) / seg(k); last = to; }
        std::vector<int64_t> over(n, 0); int64_t overs = 0, least_ = 0; // 1/1024 mm
        for (int k = 0; k + 1 < n; ++k) { const int64_t lo = fall(k) * 1024; over[k] = std::max<int64_t>(0, up[k] * 65536 / f[k] - lo); overs += over[k]; least_ += lo; }
        const int64_t share = std::max<int64_t>(0, ((int64_t)topZ - line[n - 1].z) * 1024 - least_) * 65536 / std::max<int64_t>(1, overs), lag = std::max(1, s.steps / 20);
        int64_t rest = (int64_t)line[n - 1].z * 1024;
        for (int k = n - 2; k >= 0; --k) {
            Point& p = line[k]; rest += fall(k) * 1024 + over[k] * share / 65536;
            const int64_t was_ = (int64_t)p.z * 1024 + p.rest, z = was_ + (rest - was_) / lag;
            p.z = (int32_t)FloorDiv(z, 1024); p.rest = (int32_t)(z - (int64_t)p.z * 1024);
        }
    }
    // Levels: the river kernel's implicit cut, lower end first.
    void down() {
        const int n = (int)line.size();
        if (s.keep) keepUp();
        else for (int k = n - 2; k >= 0; --k) {
            Point& p = line[k];
            const int64_t c = std::max<int64_t>(0, cellAt(p.x, p.y));
            const int64_t was_ = p.z + (top.empty() ? lift(c) : Eased(lift(c), top[c] - p.z, ease)), low = line[k + 1].z;
            const int64_t f = power(k);
            const int64_t z = was_ > low ? (was_ * 65536 + f * low) / (65536 + f) : was_;
            p.z = (int32_t)std::max<int64_t>(z, low + fall(k));
        }
        line[0].z = std::max(line[0].z, topZ); // the skeleton's level at the upper end
        int64_t most = topZ;
        for (int k = 1; k < n - 1; ++k) { most -= fall(k - 1); line[k].z = (int32_t)std::min<int64_t>(line[k].z, most); }
        line[0].z = topZ;
    }
    int step = 0;
    int64_t lift(int64_t c) const { if (!rise.empty()) return (int64_t)rise[c] * (step + 1 - riseFrom) / riseCount - (int64_t)rise[c] * (step - riseFrom) / riseCount; const int64_t all = (int64_t)up[c] * s.uplift / 100; return all * (step + 1) / s.steps - all * step / s.steps; } // this step's part, no rounding loss

    // `lip`: how much of a move the river makes here, 1/65536: none within two steps of the line of a waterfall, all from ten on; and none
    // where the bed would lie kHang over the ground it moves to (`to`, mm), all where it would lie at most half of that over it.
    static constexpr int64_t kHang = 10000; // mm
    int64_t room(const Point& p, int64_t to) const {
        return std::min(std::clamp<int64_t>(kHang - (p.z - Depth(p) - to), 0, kHang / 2) * 65536 / (kHang / 2), offFall(p));
    }
    int64_t offFall(const Point& p) const {
        int64_t free = 65536;
        for (const Fall& a : falls) {
            const int64_t vx = a.x1 - a.x0, vy = a.y1 - a.y0, wx = p.x - a.x0, wy = p.y - a.y0, len2 = std::max<int64_t>(1, vx * vx + vy * vy), u = std::clamp<int64_t>(wx * vx + wy * vy, 0, len2);
            const int64_t part = u * 1024 / len2, d = Len(wx - vx * part / 1024, wy - vy * part / 1024);
            free = std::min(free, std::clamp<int64_t>(d - 2 * gap, 0, 8 * gap) * 65536 / (8 * gap));
        }
        return free;
    }
    void sideways() {
        const int n = (int)line.size();
        std::vector<int64_t> shift(n, 0), smooth(n, 0);
        int64_t sum = 0, norm = 0; // 1/65536
        std::vector<int64_t> bends(n, 0), hold(n, 0);
        const int64_t depth = deep; // mm
        for (int k = 1; k + 1 < n; ++k) {
            const Point &a = line[k - 1], &p = line[k], &b = line[k + 1];
            const int64_t ax = p.x - a.x, ay = p.y - a.y, bx = b.x - p.x, by = b.y - p.y, la = std::max<int64_t>(1, Len(ax, ay)), lb = std::max<int64_t>(1, Len(bx, by));
            const int64_t cross = (ax * by - ay * bx) / la * 65536 / lb, dot = ax * bx + ay * by;
            const int64_t turn = dot >= 0 ? cross : cross >= 0 ? 65536 : -65536;
            // width / radius, 1/65536, > 0 to the left. Linear: a rate that falls again for tight bends was tried and froze corners
            bends[k] = turn * width * U * 2 / (la + lb);
        }
        for (int k = 1; k + 1 < n; ++k) hold[k] = (bends[k - 1] * s.even + (100 - 2 * s.even) * bends[k] + bends[k + 1] * s.even) / 100;
        for (int k = 1; k + 1 < n; ++k) {
            const Point &a = line[k - 1], &p = line[k], &b = line[k + 1];
            const int64_t la = std::max<int64_t>(1, Len(p.x - a.x, p.y - a.y)), bend = hold[k];
            // exp(-2 Cf la / depth) as (1 - x/16)^16
            const int64_t x = std::min<int64_t>(8 * 65536, 2 * s.friction * la * 64 / depth); // la/1024 m, Cf/1000, depth/1000 m
            int64_t g = 65536 - x / 16; for (int q = 0; q < 4; ++q) g = g * g / 65536;
            // the flow swings a little by itself (bars): noise 5 widths long that changes 40 times in a run; only its size is ours
            const int64_t swing = (int64_t)Noise(p.x / U, p.y / U, 5 * width, seed + 100 + step * 40 / s.steps) * 2 * s.push / 1000;
            sum = bend + swing + sum * g / 65536; norm = 65536 + norm * g / 65536;
            const int64_t rate = -bend + sum * 65536 / norm * 5 / 2;
            // the bank it moves against, half a width and a cell out: > 0 moves to the right of the flow
            const int64_t tx = b.x - a.x, ty = b.y - a.y, tl = std::max<int64_t>(1, Len(tx, ty)), side = rate >= 0 ? 1 : -1;
            const int64_t out = ((int64_t)p.half * U / 640 + U * kCell * 3 / 2) * side;
            const int64_t c = cellAt(p.x + ty * out / tl, p.y - tx * out / tl);
            if (c < 0) continue;
            if (!mask.empty()) { // it stops before a divide, where the slope up to it would be steeper than 0.6: the far side cannot answer
                bool stop = false;
                for (int q = 0; q <= 20 && !stop; ++q) {
                    const int64_t far = out + side * q * U * kCell, o = cellAt(p.x + ty * far / tl, p.y - tx * far / tl);
                    if (o < 0) stop = true; else if (!coast.empty() && coast[o]) break; else if (!mask[o]) { stop = q < 3 || h[o] - p.z > q * kCell * 600; break; } // and never into the next unit, where it can cut no channel
                }
                if (stop) continue;
            }
            const int64_t high = std::max<int64_t>(0, h[c] - p.z), whole = depth + high; // the bank from the river's bed to its top, mm
            const int64_t loose = std::clamp<int64_t>(sed[c], 0, whole), rest = whole - loose;
            // the time a bank takes is its loose part's and its rock's (the mean of the beds in it) one after the other
            int64_t soft = 1000;
            if (rest > 0) {
                const int64_t rock = std::min<int64_t>(1080, RockHard(column(c), (int32_t)(p.z - depth + rest / 2), (int)std::clamp<int64_t>(rest / 200, 11, 400)));
                int64_t ease = 1000; for (int q = 0; q < s.steep; ++q) ease = ease * (1100 - rock) / 1000; // of 1000
                const int64_t rate = std::max<int64_t>(1, ease * s.wall); // of 1000000
                soft = std::max<int64_t>(1, 1000 * whole / (loose + rest * 1000000 / rate));
            }
            int64_t side0 = high;
            if (s.hills) for (int q = 1; q <= 20; ++q) {
                const int64_t far = out + side * q * U * kCell, o = cellAt(p.x + ty * far / tl, p.y - tx * far / tl);
                if (o < 0 || (!mask.empty() && !mask[o])) break;
                side0 = std::max<int64_t>(side0, (int64_t)h[o] - p.z - q * kCell * s.hills);
            }
            const int64_t hold0 = std::max<int64_t>(1, bears * s.bank / 100); // what falls has to be carried off
            int64_t pass = s.hills ? 65536 : 0; for (int q = 0; q < s.grip; ++q) pass = pass * side0 / std::max<int64_t>(1, bears * s.side / 100);
            const int64_t free = ((int64_t)1 << 32) / (65536 + std::min<int64_t>(pass, 65536 * 4096));
            int64_t slow = 65536; // 1/65536, of `over`
            if (s.over > 1) {
                const int64_t own = std::max<int64_t>(1, Depth(p)), dry = std::max<int64_t>(0, side0 - Bar(p.half / 64) - own * s.flood / 1000); // mm over the highest floods
                slow += (s.over - 1) * (dry * dry * 65536 / (dry * dry + own * own));
            }
            const int k2 = std::min(n - 1, k + 8);
            const int64_t slope = ((int64_t)p.z - line[k2].z) * U / std::max<int64_t>(1, seg(k) * (k2 - k) / U); // mm per 1024 m
            const int64_t full = width * U * s.swing / (s.steps * s.moves); // 1/1024 m for rate 1
            int64_t v = full * rate / 65536 * soft / 1000 * hold0 / (hold0 + high) * free / 65536 * 10000 / (10000 + std::max<int64_t>(0, slope));
            if (slow > 65536) v = v * 65536 / slow;
            if (s.lip) v = v * room(p, h[c]) / 65536;
            const int e = coast.empty() ? std::min(k, n - 1 - k) : k; if (e < 8) v = v * (e - 1) / 8; // the ends stay
            shift[k] = std::clamp<int64_t>(v, -gap / 4, gap / 4);
        }
        for (int k = 1; k + 1 < n; ++k) smooth[k] = (shift[k - 1] + 2 * shift[k] + shift[k + 1]) / 4;
        std::vector<Point> to(line);
        const int rim = coast.empty() ? 8 : 1; // the sea lies at the unit's edge
        const int64_t x0 = (i0 + rim) * kCell * U, y0 = (j0 + rim) * kCell * U, x1 = (i0 + W - rim) * kCell * U, y1 = (j0 + D - rim) * kCell * U;
        for (int k = 1; k + 1 < n; ++k) {
            const int64_t tx = line[k + 1].x - line[k - 1].x, ty = line[k + 1].y - line[k - 1].y, tl = std::max<int64_t>(1, Len(tx, ty));
            to[k].x = std::clamp(line[k].x + ty * smooth[k] / tl, x0, x1); to[k].y = std::clamp(line[k].y - tx * smooth[k] / tl, y0, y1);
        }
        if (!coast.empty()) { to[n - 1].x = std::clamp(line[n - 1].x + to[n - 2].x - line[n - 2].x, x0, x1); to[n - 1].y = std::clamp(line[n - 1].y + to[n - 2].y - line[n - 2].y, y0, y1); }
        line.swap(to);
    }
    // The end of a reach that ends in the sea: at the first point in the sea, or on by the shortest way to it.
    void toShore() {
        if (coast.empty()) return;
        auto at = [&](const Point& p) { const int64_t c = cellAt(p.x, p.y); return c >= 0 && coast[c]; };
        for (size_t k = 8; k + 1 < line.size(); ++k) if (at(line[k])) { line.resize(k + 1); break; }
        if (!at(line.back())) {
            const Point p = line.back(); const int64_t i = FloorDiv(p.x + U * kCell / 2, U * kCell) - i0, j = FloorDiv(p.y + U * kCell / 2, U * kCell) - j0;
            int64_t best = INT64_MAX, bx = 0, by = 0;
            for (int64_t y = std::max<int64_t>(0, j - 30); y <= std::min<int64_t>(D - 1, j + 30); ++y)
                for (int64_t x = std::max<int64_t>(0, i - 30); x <= std::min<int64_t>(W - 1, i + 30); ++x) {
                    if (!coast[y * W + x]) continue;
                    const int64_t d = (x - i) * (x - i) + (y - j) * (y - j); if (d < best) { best = d; bx = (i0 + x) * kCell * U; by = (j0 + y) * kCell * U; }
                }
            if (best != INT64_MAX) {
                const int64_t steps = std::max<int64_t>(1, Len(bx - p.x, by - p.y) / gap);
                for (int64_t q = 1; q <= steps; ++q) { Point e = p; e.x = p.x + (bx - p.x) * q / steps; e.y = p.y + (by - p.y) * q / steps; line.push_back(e); }
            }
        }
        line.back().z = 0;
    }
    // Points back to about half a width apart; then necks narrower than one width are cut, the upper ones first.
    void tidy() {
        std::vector<Point> to; to.reserve(line.size() + 16);
        const int n = (int)line.size();
        to.push_back(line[0]);
        for (int k = 1; k < n; ++k) {
            const Point a = to.back(), b = line[k];
            const int64_t len = Len(b.x - a.x, b.y - a.y);
            if (len < gap * 6 / 10 && k + 1 < n) continue;
            if (len > gap * 3 / 2) {
                const Point &p = to.size() > 1 ? to[to.size() - 2] : a, &q = line[std::min(k + 1, n - 1)];
                to.push_back({ FloorDiv(9 * (a.x + b.x) - p.x - q.x, 16), FloorDiv(9 * (a.y + b.y) - p.y - q.y, 16), (int32_t)FloorDiv((int64_t)a.z + b.z, 2), (int32_t)(((int64_t)a.area + b.area) / 2), (a.half + b.half) / 2, (a.asks + b.asks) / 2 });
            }
            to.push_back(b);
        }
        line.swap(to);
        const int64_t neck = width * U; // between the middles: the banks touch
        for (int i = 0; i < (int)line.size(); ++i) {
            int cutAt = -1;
            for (int j = i + 8; j < (int)line.size(); ++j) {
                const int64_t dx = line[j].x - line[i].x, dy = line[j].y - line[i].y;
                if (std::abs(dx) < neck && std::abs(dy) < neck && dx * dx + dy * dy < neck * neck) cutAt = j;
            }
            if (cutAt < 0) continue;
            int64_t sx = 0, sy = 0, len = 0;
            for (int j = i; j < cutAt; ++j) { sx += line[j].x / U; sy += line[j].y / U; len += seg(j) / U; }
            loops.push_back({ step, sx / (cutAt - i), sy / (cutAt - i), len });
            line.erase(line.begin() + i + 1, line.begin() + cutAt);
        }
        // A river cannot turn within its own width: tighter bends (cut-offs leave them) are eased, with a neighbour on each side.
        const int m = (int)line.size(); std::vector<uint8_t> tight(m);
        for (int pass = 0; pass < 12; ++pass) {
            bool any = false; std::fill(tight.begin(), tight.end(), 0);
            for (int k = 1; k + 1 < m; ++k) {
                const Point &a = line[k - 1], &p = line[k], &b = line[k + 1];
                const int64_t ax = p.x - a.x, ay = p.y - a.y, bx = b.x - p.x, by = b.y - p.y, la = std::max<int64_t>(1, Len(ax, ay)), lb = std::max<int64_t>(1, Len(bx, by));
                const int64_t cross = std::abs(ax * by - ay * bx) / la * 65536 / lb, turn = ax * bx + ay * by >= 0 ? cross : 65536;
                if (turn * width * U * 2 / (la + lb) * s.radius > 65536 * 100) { tight[k] = tight[k - 1] = tight[k + 1] = 1; any = true; }
            }
            if (!any) break;
            to = line;
            for (int k = 1; k + 1 < m; ++k) if (tight[k] && (!s.lip || offFall(to[k]))) { line[k].x = FloorDiv(to[k - 1].x + 2 * to[k].x + to[k + 1].x, 4); line[k].y = FloorDiv(to[k - 1].y + 2 * to[k].y + to[k + 1].y, 4); }
        }
    }

    // One step of the river: the ground rises, the levels, the shifts, the cut-offs, the bed and the silt.
    void advance() {
        uplift(); down();
        for (int k = 0; k < s.moves; ++k) { sideways(); tidy(); toShore(); }
        for (int k = (int)line.size() - 2; k > 0; --k) line[k].z = (int32_t)std::max<int64_t>(line[k].z, line[k + 1].z + fall(k)); // after cut-offs
        int64_t most = topZ; for (int k = 1; k + 1 < (int)line.size(); ++k) { most -= fall(k - 1); line[k].z = (int32_t)std::min<int64_t>(line[k].z, most); } // and never over the held upper end
        widths(false); draw(); channel(true);
    }
    // The grid it works on, empty.
    void place(int64_t i, int64_t j, int w, int d) {
        i0 = i; j0 = j; W = w; D = d; const size_t N = (size_t)W * D;
        for (auto* v : { &h, &sed, &up, &rain, &hard, &nearD, &nearZ, &nearHalf, &nearDeep, &water, &lake, &rise }) v->assign(N, 0);
        for (auto& v : col) v.assign(N, 0);
        was.assign(N, 0); wetBefore.assign(N, 0); owe.assign(N, 0); shut.assign(N, 0); mask.assign(N, 0); coast.clear(); even.clear();
    }
    // The rise in spells (`spells`): how quickly the ground rises in the middle of a step, by noise in time whose knots are fields over
    // the place, so that neither the times nor the sizes of the spells are the same along a valley, and none comes at even times. The
    // river's levels do not rise with it: what the river left before a quick spell stands higher over it than what it left after.
    // Only when the ground rises is changed: every cell has got its whole rise at the end.
    struct Spell { int count; int64_t wide; }; // knots in a run; m
    static constexpr Spell kSpells[2] = { { 13, 3000 }, { 29, 1700 } };
    std::vector<int64_t> quickAll, quickPast; std::vector<int32_t> even, got, evenNow; // mm: what an even rise would have given by now, what the ground got, the even rise of this step
    int64_t held(size_t c) const { return even.empty() ? 0 : (int64_t)even[c] - got[c]; } // what the ground has still to get
    int64_t quick(int64_t x, int64_t y, int at, int of) const {
        int64_t v = 0;
        for (int q = 0; q < 2; ++q) {
            const uint64_t own = seed + 400 + 100 * q;
            const int64_t t = (2 * at + 1) * (int64_t)32768 * kSpells[q].count / of + 2 * (int64_t)Noise(x, y, 2 * kSpells[q].wide, own); // knots, 1/65536; they come up to one knot sooner or later by the place
            const int64_t k = FloorDiv(t, 65536), u = t - k * 65536;
            v += (Noise(x, y, kSpells[q].wide, own + 10 + (uint64_t)k) * (65536 - u) + Noise(x, y, kSpells[q].wide, own + 11 + (uint64_t)k) * u) / 65536;
        }
        v = std::clamp<int64_t>(32768 + v, 0, 65535) / 64; // 0 to 1023
        v = v * v / 1024 * v / 1024;
        return 1 + v * v; // the sixth power: a fifth of the time brings about two thirds of what comes in spells
    }
    // The even rise is reckoned on as if the ground had got it (h + held), the cap too, so the spells do not feed back on how much rises.
    // It goes on an account, and `rise` is what the spells give of it by now; what the cap keeps back stays on the account.
    void inSpells(const std::vector<int32_t>& cells, int at, int of) {
        const bool start = even.empty();
        if (start) { quickAll.assign(h.size(), 0); quickPast = quickAll; even.assign(h.size(), 0); got = evenNow = even; }
        ParallelCells(cells.size(), threads, [&](size_t a) {
            const int32_t c = cells[a]; const int64_t x = (i0 + c % W) * kCell, y = (j0 + c / W) * kCell;
            if (start) for (int q = 0; q < of; ++q) quickAll[c] += quick(x, y, q, of);
            quickPast[c] += quick(x, y, at, of);
            evenNow[c] = (int32_t)(top.empty() ? rise[c] : Eased(rise[c], top[c] - h[c] - held(c), ease)); even[c] += evenNow[c];
            const int64_t share = ((1000 - s.spells) * (65536 * (int64_t)(at + 1) / of) + s.spells * (quickPast[c] * 65536 / quickAll[c])) / 1000; // of the whole rise, by now
            rise[c] = (int32_t)(at + 1 == of ? held(c) : std::max<int64_t>(0, even[c] * share * of / (65536 * (int64_t)(at + 1)) - got[c]));
        });
    }
    void uplift() {
        ParallelCells(h.size(), threads, [&](size_t c) {
            const int x = (int)(c % W), y = (int)(c / W);
            if (!x || !y || x == W - 1 || y == D - 1) return;
            const int32_t up = (int32_t)(top.empty() ? lift((int64_t)c) : Eased(lift((int64_t)c), (int64_t)top[c] - h[c], ease));
            h[c] += up; if (!gave.empty()) gave[c] += up;
        });
    }
    // Ground steeper than it can hold slides to its lower neighbours; `creep`: and all of it creeps a little.
    void slides(bool creep) {
        const int nb[8] = { -1, 1, -W, W, -W - 1, -W + 1, W - 1, W + 1 };
        auto stand = [&](size_t c) { return (int64_t)kCell * (sed[c] > 500 ? 600 : 450 + (int64_t)hard[c] * 16 / 10); }; // mm over a cell
        auto give = [&](size_t c, size_t o, int k) -> int64_t { // from c to o, c higher
            const int64_t f = (int64_t)h[c] - h[o], most = k < 4 ? stand(c) : stand(c) * 1448 / 1024;
            int64_t g = f > most ? (f - most) / (k < 4 ? 8 : 16) : 0;
            if (creep) g += f * (sed[c] > 500 ? 11 * s.creep : 1200 - hard[c]) / ((k < 4 ? 1 : 2) * 1000 * 512);
            return g;
        };
        std::vector<int32_t> to(h);
        ParallelCells(h.size(), threads, [&](size_t c) {
            const int x = (int)(c % W), y = (int)(c / W);
            if (!x || !y || x == W - 1 || y == D - 1) return;
            int64_t d = 0;
            for (int k = 0; k < 8; ++k) { const size_t o = c + nb[k]; if (h[o] < h[c]) d -= give(c, o, k); else if (h[o] > h[c]) d += give(o, c, k); }
            to[c] = (int32_t)(h[c] + d);
        });
        ParallelCells(h.size(), threads, [&](size_t c) { sed[c] = std::max(0, sed[c] + to[c] - h[c]); });
        h.swap(to);
    }
    void refresh() { ParallelCells(h.size(), threads, [&](size_t c) { hard[c] = RockHard(column(c), h[c], kCell); }); }
    // The river kernel over the box: the channel and the box's edge are outlets. steps 0: only the lakes.
    void sides(int cut) {
        const size_t N = h.size();
        std::vector<int32_t> z(h), none(N, 0), silt(N, 0);
        std::vector<uint8_t> type(N, kFree);
        for (size_t c = 0; c < N; ++c) {
            const int x = (int)(c % W), y = (int)(c / W);
            if (wet(c)) { type[c] = kOutlet; z[c] = nearZ[c]; }
            else if (!x || !y || x == W - 1 || y == D - 1) type[c] = kOutlet;
            else if (was[c] && nearD[c] != INT32_MAX && h[c] < nearZ[c] + Bar(nearHalf[c]) - 200) type[c] = kFixed; // old beds: silt() fills them
        }
        RiverGrid g;
        g.W = W; g.D = D; g.cell = kCell; g.threads = threads; g.i0 = i0; g.j0 = j0; g.seed = seed;
        g.steps = cut ? 1 : 0; g.cut = cut; g.jitter = 400; g.capRef = s.carry;
        g.up = none.data(); g.rain = rain.data(); for (int k = 0; k < kColumnFields; ++k) g.rock.f[k] = col[k].data();
        g.h = z.data(); g.sed = silt.data(); g.type = type.data(); g.in = inflow;
        SolveRivers(g);
        for (size_t c = 0; c < N; ++c) {
            lake[c] = wet(c) ? 0 : std::max(0, g.fill[c] - z[c]);
            if (type[c] != kFree || !cut) continue;
            sed[c] = std::max(0, sed[c] + z[c] - h[c]); h[c] = z[c];
        }
    }

    void save(const std::string& dir, const std::string& name) {
        sides(0);
        auto field = [&](const char* what, const std::vector<int32_t>& v) {
            FILE* f = fopen((dir + "/" + name + "." + what + ".fld").c_str(), "wb"); if (!f) return;
            struct { char id[8]; uint64_t key, hash; int64_t i, j; int32_t w, h, cell, pad; } head = { { 'M', 'O', 'V', 'I', 'N', 'G', '1', 0 }, 0, 0, i0, j0, W, D, kCell, 0 };
            static_assert(sizeof head == 56);
            fwrite(&head, sizeof head, 1, f); fwrite(v.data(), 4, v.size(), f); fclose(f);
        };
        for (size_t c = 0; c < h.size(); ++c) water[c] = nearD[c] == INT32_MAX ? 5000000 : (nearD[c] - nearHalf[c]) * 100;
        std::vector<int32_t> old(was.begin(), was.end());
        field("height", h); field("water", water); field("lake", lake); field("sediment", sed); field("was", old); field("hard", hard); field("near", nearD);
        saveLine(dir, name);
    }
    void saveLine(const std::string& dir, const std::string& name) const {
        if (FILE* f = fopen((dir + "/" + name + ".line.txt").c_str(), "w")) {
            for (const Point& p : line) fprintf(f, "%.2f %.2f %d %d %.1f %lld\n", p.x / 1024.0, p.y / 1024.0, p.z, p.area, p.half / 320.0, (long long)Depth(p)); // and width m, depth mm
            fclose(f);
        }
        // for the measures: the mean rock from the bed to 5 and to 20 m over the water at each point, and the beds' lowest and highest there
        if (FILE* f = fopen((dir + "/" + name + ".rock.txt").c_str(), "w")) {
            for (const Point& p : line) {
                const Column k = rock.empty() ? column((size_t)std::max<int64_t>(0, cellAt(p.x, p.y))) : rock[(size_t)(&p - line.data())]; const int32_t d = (int32_t)deep;
                int32_t lo = 2000, hi = 0; for (int q = -2; q <= 20; ++q) { const int32_t v = RockHard(k, p.z + q * 1000, kCell); lo = std::min(lo, v); hi = std::max(hi, v); }
                fprintf(f, "%d %d %d %d %d\n", RockHard(k, p.z + (5000 - d) / 2, (5000 + d) / 200), RockHard(k, p.z + (20000 - d) / 2, (20000 + d) / 200), lo, hi, k.bed);
            }
            fclose(f);
        }
    }
    uint64_t hash() const {
        uint64_t v = 1469598103934665603ull;
        auto add = [&](int64_t a) { v = (v ^ (uint64_t)a) * 1099511628211ull; v ^= v >> 29; };
        for (int32_t a : h) add(a);
        for (const Point& p : line) { add(p.x); add(p.y); add(p.z); }
        return v;
    }
    double tLine = 0, tSlides = 0, tSides = 0; int64_t strip = 0; // wall seconds; cells in the strip, summed over the steps
    static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
    void run(const std::string& dir) {
        refresh(); draw();
        if (!dir.empty()) { save(dir, "moving-0"); }
        FILE* tracks = dir.empty() ? nullptr : fopen((dir + "/moving-tracks.txt").c_str(), "w");
        for (step = 0; step < s.steps; ++step) {
            const double t0 = now();
            advance();
            for (int32_t d : nearD) strip += d != INT32_MAX;
            const double t1 = now();
            for (int k = 0; k < 3 * std::max(1, 400 / s.steps); ++k) slides(k % 3 == 0);
            channel(false);
            const double t2 = now();
            const int every = std::max(1, s.steps / 40); // the side streams: 40 times in a run
            if (step % every == every - 1) { sides(std::max(1, s.cut * every / s.steps)); refresh(); }
            const double t3 = now();
            tLine += t1 - t0; tSlides += t2 - t1; tSides += t3 - t2;
            if (tracks && step % 10 == 9) { for (const Point& p : line) fprintf(tracks, "%.1f %.1f ", p.x / 1024.0, p.y / 1024.0); fprintf(tracks, "\n"); }
            const int part = (step + 1) * 4 / s.steps;
            if (!dir.empty() && (step + 1) * 4 % s.steps == 0) save(dir, "moving-" + std::to_string(part));
        }
        if (tracks) fclose(tracks);
        --step;
    }
};

// Today's course10: does the river's level fall downstream? The same levels as Course() works out (its place()), node by node
// on rivers of 1 km2 and more; and the bed it left in the ground, the lowest wet cell within 30 m of the node.
inline void CourseLevels(const Result& r, const Box& area) {
    const Field &A = r.fields.at("rivers25.area"), &dn = r.fields.at("rivers25.down"), &H = r.fields.at("slopes10.height"), &C = r.fields.at("course10.height"), &Wa = r.fields.at("course10.water"), &L = r.fields.at("rivers25.lake");
    struct Spot { int64_t i, j; };
    auto next = [&](Spot& s) { const int32_t d = dn.at(s.i, s.j); if (d < 0 || A.at(s.i, s.j) < 1000) return false; s.i += d % 3 - 1; s.j += d / 3 - 1; return true; };
    auto donor = [&](Spot& s) {
        Spot b{}; int32_t top = 999;
        for (int y = -1; y <= 1; ++y) for (int x = -1; x <= 1; ++x) { Spot q{ s.i + x, s.j + y }, t = q; if ((x || y) && A.at(q.i, q.j) > top && next(t) && t.i == s.i && t.j == s.j) { top = A.at(q.i, q.j); b = q; } }
        if (top == 999) return false;
        s = b; return true;
    };
    auto ground = [&](const Spot& s) { return H.at(FloorDiv(s.i * 25 + 5, 10), FloorDiv(s.j * 25 + 5, 10)); };
    auto level = [&](const Spot& n) {
        Spot up[6], down[6]; int nu = 0, nd = 0;
        for (Spot q = n; nu < 6 && donor(q);) up[nu++] = q;
        for (Spot q = n; nd < 6 && next(q);) down[nd++] = q;
        const int m = std::min(nu, nd); int64_t sz = (int64_t)ground(n) * 7, sw = 7;
        for (int k = 0; k < m; ++k) { sz += ((int64_t)ground(up[k]) + ground(down[k])) * (6 - k); sw += 2 * (6 - k); }
        return FloorDiv(sz, sw);
    };
    auto bed = [&](const Spot& n) {
        int32_t z = INT32_MAX; const int64_t x = FloorDiv(n.i * 25 + 5, 10), y = FloorDiv(n.j * 25 + 5, 10);
        for (int b = -3; b <= 3; ++b) for (int a = -3; a <= 3; ++a) if (a * a + b * b <= 9 && Wa.at(x + a, y + b) < 0) z = std::min(z, C.at(x + a, y + b));
        return z;
    };
    struct Count { int64_t n = 0, rises = 0, over = 0, most = 0; Spot at{}; void add(int64_t d, Spot s) { ++n; if (d > 0) ++rises; if (d > 100) ++over; if (d > most) { most = d; at = s; } } } raw, lev, big, bot;
    for (int64_t j = area.y0 / 25 + 20; j <= area.y1 / 25 - 20; ++j)
        for (int64_t i = area.x0 / 25 + 20; i <= area.x1 / 25 - 20; ++i) {
            const Spot n{ i, j }; Spot d = n;
            if (A.at(i, j) < 1000 || ground(n) <= 0 || !next(d) || L.at(i, j) >= 500 || L.at(d.i, d.j) >= 500 || ground(d) <= 0) continue;
            raw.add((int64_t)ground(d) - ground(n), n);
            const int64_t v = level(d) - level(n);
            Spot back = d; const bool main = donor(back) && back.i == i && back.j == j; // not a side stream's last link
            if (main) { lev.add(v, n); if (A.at(i, j) >= 20000) big.add(v, n); }
            const int32_t a = bed(n), b = bed(d);
            if (main && a != INT32_MAX && b != INT32_MAX) bot.add((int64_t)b - a, n);
        }
    auto say = [](const char* what, const Count& c) { printf("course10 levels: %-34s links %lld, rises %lld (%.1f%%), over 0.1 m %lld, largest %.2f m at %lld %lld\n", what, (long long)c.n, (long long)c.rises, 100.0 * c.rises / std::max<int64_t>(1, c.n), (long long)c.over, c.most / 1000.0, (long long)c.at.i * 25, (long long)c.at.j * 25); };
    say("ground at the 25 m nodes", raw); say("the level it draws with", lev); say("the same, rivers over 20 km2", big); say("the bed left in the ground", bot);
}

inline bool RunMoving(const Result& r, const Config& cfg, const MovingSettings& s) {
    MovingRiver m; m.s = s;
    if (!m.load(r, cfg)) { printf("moving: no reach fits\n"); return false; }
    const size_t mid = m.h.size() / 2;
    printf("moving: seed %llu, box %lld %lld m, %d x %d cells, width %lld m, line %.2f km, levels %.1f to %.1f m, uplift %.1f m, %zu inflows, least fall %.2f permille\n", (unsigned long long)cfg.seed,
           (long long)m.i0 * 10, (long long)m.j0 * 10, m.W, m.D, (long long)m.width, (m.line.size() - 1) * m.gap / 1024e3, m.line[0].z / 1000.0, m.line.back().z / 1000.0, m.up[mid] * s.uplift / 100 / 1000.0, m.inflow.size(), m.least / 1024.0);
    for (size_t k = 0; k < std::min<size_t>(6, m.tries.size()); ++k) { const auto& q = m.tries[k]; printf("moving: reach %lld %lld: fall %lld permille, hardness %d to %d, uplift %lld m, %.0f km2\n", (long long)q.x, (long long)q.y, (long long)q.fall, q.lo, q.hi, (long long)q.rise, q.area / 1000.0); }
    const size_t start = m.line.size();
    const auto t0 = std::chrono::steady_clock::now();
    m.run(cfg.dir);
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    int rises = 0, flat = 0; int64_t most = 0, len = 0;
    for (size_t k = 0; k + 1 < m.line.size(); ++k) { const int64_t d = (int64_t)m.line[k + 1].z - m.line[k].z; rises += d > 0; flat += d == 0; most = std::max(most, d); len += m.seg((int)k); }
    printf("moving: %d steps in %.2f s (%.3f s per km2 on %d threads); line %zu -> %zu points, %.2f km; %zu cut-offs; level: %d rises, largest %.3f m, %d flat links\n", s.steps, sec, sec / (m.W * m.D / 10000.0), m.threads, start, m.line.size(), len / 1024e3, m.loops.size(), rises, most / 1000.0, flat);
    const double km2 = m.strip / (double)s.steps / 10000, all = m.W * m.D / 10000.0;
    printf("moving: line, channel and silt %.2f s (%.3f s per km2 of strip, %.2f km2); slides %.2f s and side streams %.2f s over the box (%.3f and %.3f s per km2)\n", m.tLine, m.tLine / km2, km2, m.tSlides, m.tSides, m.tSlides / all, m.tSides / all);
    for (const auto& l : m.loops) printf("moving: cut-off at step %d, %lld %lld m, %lld m long\n", l.step, (long long)l.x, (long long)l.y, (long long)l.length);
    printf("moving: hash %016llx\n", (unsigned long long)m.hash());
    if (cfg.dir.empty() || !s.check) return true;
    MovingRiver again; again.s = s; Config c1 = cfg; c1.threads = cfg.threads == 1 ? 5 : 1; // the thread count must change nothing
    if (!again.load(r, c1)) return false;
    again.run("");
    printf("moving: %d thread(s): hash %016llx, %s\n", c1.threads, (unsigned long long)again.hash(), again.hash() == m.hash() ? "the same" : "DIFFERS");
    return again.hash() == m.hash();
}

} // namespace stack

#endif // STACK_MOVING_RIVER_H

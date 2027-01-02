#ifndef STACK_FINE_EROSION_H
#define STACK_FINE_EROSION_H

// (#2516 new stack, board 12117 D) One erosion pass at 10 m on the finished rivers: layer "fine10", the last of the thin
// stack (board 12168). It took the place of the drawn draws, benches and ledges (stacksim --drawn brings those back).
// RunFine (stacksim --erode) runs the same pass once more over a box, with settings, measures and files of its own.
//
// Per step: flood and route, sum the rain, cut (the river kernel's implicit formula against the bed at the node's height),
// then shed what stands too steep. Nothing is drawn; relief comes from water, gravity and the rock's hardness.
//
// UNITS. A unit is all ground that drains into one river piece between two junctions (rivers25, 1 km2 and more), and no
// piece leaves its 1 km square, so that a unit fits into the margin that is read round the area asked for. The wet
// channel (course10), lakes and the sea are outlets at a fixed level, and no water or sediment crosses a unit's border
// during the steps. So a unit needs nothing of its neighbours during the steps, one thread takes one unit, and thread
// count, order and the area asked for change nothing. A closing pass of `closing` sweeps then works on finished units only.
//
// THE JOINED STAGE (board 12177, stacksim --erode --fine-set river=1): one reach moves sideways (moving_river.h) in the same
// steps. All ground that drains to the reach, with the lowest pieces of its side rivers, is one unit; there is no strip with
// an edge of its own. Inside that unit's step the river takes its share of its own steps (level, shift, cut-offs, bed, silt,
// falling banks), then the pass floods, cuts and creeps over floor and slopes alike with the river where it is now.
//
// The cut: Braun and Willett 2013, doi 10.1016/j.geomorph.2012.10.008, slope exponent 1, as SolveRivers has it. The split
// over two neighbours: Tarboton 1997. Both written anew here, in integers.
#include <time.h>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <map>
#include <memory>
#include <string>
#include <thread>
#include "fine_sweep.h"
#include "frame.h"
#include "layers_rivers.h"
#include "moved_reach.h"
#include "moving_river.h"

namespace stack {

struct FineSettings {
    int box = 2000;     // m
    int64_t atX = 0, atY = 0; // m: the box's middle
    int steps = 30;
    int cut = 1000;     // K dt of the whole run, permille
    int uplift = 100;   // percent of what `rule` says
    int rule = 3;       // where the uplift comes from. The 25 m stage decides the height, this pass only the shape of the ground.
                        // 0: the uplift field over the whole run (the rivers do not rise, so 100 lifts the sides over them).
                        // 1: what the 25 m solve would cut off this spot in the run, by its own slope and flow (its balance).
                        // 2, 3: the field of 0 or 1, times one factor per unit and step that gives back the mean height lost
    int cap = 2000;     // mm: no node ends higher than this over its start, but where the river lays down silt. The rise eases off towards
                        // it, and the mean height gives way first. Without it ground beside a stream that had moved away grew by up
                        // to 32 m, and dams at the 25 m ground's notches were silted up to their rims. 0: no cap
    int ease = 500;     // mm: over the last so many below the cap the rise fades out
    int sweeps = 90;    // slides in the whole run; loose ground slides and creeps only through the depth it has (Shares)
    int creep = 1400;   // creep in the whole run, 1/1024 of the fall to a neighbour in soft rock. Against `cut` it sets how far apart
                        // draws stand. 800, as the moving river has it: 3 times as rough at 30 m as real hills; 2400: about as rough,
                        // but broad crests; 1400 with `bend` 110: as rough as real hills, draws as far apart, crests nearer to real
    int plainSweeps = 0; // 1: the sweeps take the plain path even where SweepField::Fits holds (test only)
    int bend = 110;     // creep that grows with steepness (Roering et al. 1999, doi 10.1029/1998WR900090): times 1 / (1 - (S / Sc)^2), at most
                        // 4, with Sc this percent of what the rock stands. So a crest wears slowly and stays sharp. 0: plain creep
    int wall = 0;       // 1: the cut also brings a node down to what its rock stands above the node it drains to. It took 21 m off a steep
                        // shale box, left rims at the divides and made rough patches
    int softBeds = 0;   // 1: after the closing sweeps, a cut-only pass over dry layered nodes: lowest first, lower a node to what its
                        // stand[c] allows over each of its 8 neighbours. It only lowers; water and massive rock are never touched
    int hold = 0;       // 0: a unit's border nodes are worn like its other ground, each side on its own; 1: they stay (they stood 3 m too high)
    int closing = 8, cross = 1; // sweeps over all ground at the end; cross: they move the held nodes too
                        // In them a node moves as loose ground only through the loose depth it still has, the rest by the rock's rule (Closing)
    int split = 2;      // 1: flow over the two neighbours either side of the steepest direction (Tarboton), on the plain grid: more ruled
                        // draws, no fewer beads. 2: over the chosen neighbour and the better one beside it, by their weighted slopes
    int corner = 2000;     // a draw of this area (m2) and more that runs diagonally wears the lower of the two nodes it passes between
                        // down to its own bed. 0: off. A channel is a cell wide, and between two diagonal cells it is not (the beads)
    int outlet = 40;    // a hollow left at the end runs over: the water cuts its rim down along the way it leaves, if lower ground lies within so
                        // many nodes; else it stays, a pond. And what creep brings into a stream (`stream`) after the last cut, the
                        // stream carries off. 0: off (up to 70 dry hollows over 1 m a 20 km square, most of them where the closing sweeps had dammed a stream)
    int stream = 100000; // m2: from this area on the stream carries that creep off. At 2000 seed 42 got rougher (0.96 m over 30 m squares, 0.84 without,
                        // real hills 0.62 to 0.80); at 100000 it is 0.88, and 0 to 7 dry hollows are left. 0: none does
    int clear = 1;      // the way a hollow was given to run over is kept clear in the closing sweeps too: what creep brings into it goes with the water,
                        // however small the stream (`stream` is for all others). 0: creep closed it again, 18 dry hollows over 1 m on seed 7
    int edge = 1;       // a bank beside a river stands on the water's edge, where that really is between the nodes: its slope and creep count over the
                        // distance to it. 0: over a whole node, so a bank that runs slantwise over the nodes stood 1 to 10 m from the water
                        // with the same foot, and its height went up and down by 2 to 4 m every few nodes (the beads)
    int flat = 0;       // the flood rises by the length of the link, not by 1 mm a hop
    int span = 20;      // the beds a node sees, as RockHard's cell size: 10, the bed at its own height; 20, the mean of 4 m
    int floor = 1;      // the joined stage: 1: what the river laid down creeps at MovingSettings::creep percent; 0: as all loose ground (it wiped out the bars)
    int sides = 1;      // the joined stage: side rivers run through to the reach (their drawn channels stay in its unit, low ground shut in is
                        // no sea, a flow of 1 km2 and more is not split). 0: as before, they broke into pieces
    int mouths = 1;     // the joined stage: 1: a drawn channel that brings its water into the reach's ground is no way out of it. 0: it was, and once the
                        // bed at a side river's mouth had silted up a little its water ran back into that channel and was gone: the dry bed rose
                        // to the cap (2 m) and shut a hollow in
    int bed = 0;        // the joined stage: 1 (off: more dry nodes with it, board 14035): where water stands over a side river of 1 km2 and more, its bed lies the depth its flow and fall ask for
                        // (RiverShape) under it, all through the run; at the end everywhere, under a level that is no higher than its lower bank
                        // and does not rise down the stream from where its water comes in. 0: the bed silted
                        // up to the water's level, level with its banks, or over the water that comes in, and the river left its channel
    int corners = 1;    // the joined stage: 1: the corner rule (`corner`) once more after the closing sweeps, at the side rivers of 1 km2 and more in the reach's own
                        // unit: slides and creep had put the ground between two diagonal nodes 1 to 4 m over the bed, and the water stopped there. 0: as before
    int river = 0;      // 1: the joined stage, with the reach that MovingSettings names
                        // 2: with every reach that touches the box: each is worked once, whole, in a window of its own, and pasted in (ReachBook)
    int line[4] = {};   // m: a section from (0, 1) to (2, 3), written with the beds behind it
    int plain = 0;      // 1: the rock's beds left out (every bed as hard as the mean), to see what the beds do
    int check = 0;      // 1: other thread counts, unit order and box, compared
    std::string name = "fine";
};

// The river pass as the game gets it (--export-river): the river's steps, the ground's steps and the sweeps. For the export
// and for the check that judges its run (Stack.JoinedReachMeetsTheRiverAbove), from here alone, so they can't drift apart.
inline void GameRiverPass(MovingSettings& river, FineSettings& ground) { river.steps = 400; ground.steps = 30; ground.sweeps = 90; }

// What the pass reads. H, Wa, De: course10 (10 m); A, dn, L: rivers25 (25 m); the rest at 10 m or coarser.
struct ReachBook;
struct FineInputs {
    const Field *H = nullptr, *Wa = nullptr, *De = nullptr, *A = nullptr, *dn = nullptr, *L = nullptr, *Up = nullptr, *Ra = nullptr, *F[kColumnFields] = {};
    Box world;
    const Result* all = nullptr; const Config* cfg = nullptr; const MovingSettings* move = nullptr; ReachBook* book = nullptr; // the joined stage only
    static int32_t Read(const Field& f, int64_t x, int64_t y) { // at the 10 m node nearest to a place in m
        const int64_t i = FloorDiv(x + 5, 10), j = FloorDiv(y + 5, 10); return f.cell == 10 ? f.at(i, j) : f.spline(i * 10, j * 10);
    }
    Column column(int64_t x, int64_t y) const { Column k; int32_t* f = &k.bed; for (int q = 0; q < kColumnFields; ++q) f[q] = Read(*F[q], x, y); return k; }
    static FineInputs Of(const Result& r, const Config& cfg) {
        FineInputs v; v.world = cfg.world; v.all = &r; v.cfg = &cfg;
        v.H = &r.fields.at("course10.height"); v.Wa = &r.fields.at("course10.water"); v.De = &r.fields.at("course10.deep"); v.A = &r.fields.at("rivers25.area"); v.dn = &r.fields.at("rivers25.down"); v.L = &r.fields.at("rivers25.lake");
        v.Up = &r.at("uplift"); v.Ra = &r.at("rain"); for (int k = 0; k < kColumnFields; ++k) v.F[k] = &r.at(kColumnName[k]);
        return v;
    }
};

// One reach as it was worked, over the smallest rectangle round its unit.
struct WorkedReach {
    int32_t label = -1; int64_t i0 = 0, j0 = 0; int W = 0, D = 0; size_t nodes = 0, comes = 0; uint64_t hash = 0; bool cutOff = false; double wall = 0;
    MovingRiver start, river; // as laid; at the end. Both without their grids
    std::vector<uint8_t> in, type; std::vector<int32_t> h, sed, top, rim, area, level, was, shut, nearD, half;
    std::vector<std::pair<int32_t, int32_t>> steps; // as FineErosion::steps, in this rectangle
};

// All reaches of a world (FineSettings::river 2). Whose ground a 25 m node is comes from the record alone. A reach is worked once,
// whole, in the window its unit asks for, with the first lines of all other reaches that touch that window drawn; it reads nothing
// another reach's work gives. So neither the tile that asks, nor the area, nor the order changes it, and tiles paste it in.
struct ReachBook {
    static constexpr int kEdge = 20; // nodes between a reach's rectangle and its window's edge: the closing ring's room
    Config cfg; FineSettings s; MovingSettings mv; std::vector<Layer> list; // list: the stack to run where `given` does not reach; empty: refuse
    const Result* given = nullptr; Result own; const Result* from = nullptr; // from: what covers all reaches worked last
    Lakes lakes; std::vector<Reach> all; bool good = true;
    std::vector<int32_t> piece, owner, on, label; std::vector<uint8_t> part; // by node; by piece, -1 none; by node, -1 none; by reach; by piece as ReachParts
    struct Rect { int64_t x0 = INT64_MAX, y0 = INT64_MAX, x1 = INT64_MIN, y1 = INT64_MIN; void add(int64_t x, int64_t y) { x0 = std::min(x0, x); x1 = std::max(x1, x); y0 = std::min(y0, y); y1 = std::max(y1, y); } void add(const Rect& r) { add(r.x0, r.y0); add(r.x1, r.y1); } };
    std::vector<Rect> ground, way; // 10 m nodes: the unit's 25 m ground and the river's nodes, FineErosion::kRound more each way
    std::map<int32_t, WorkedReach> done; std::map<int32_t, MovingRiver> lines;

    ReachBook(const Result& r, const Config& c, const FineSettings& set, const MovingSettings& m, const std::vector<Layer>* l);
    std::vector<int32_t> touch(int64_t x0, int64_t y0, int64_t x1, int64_t y1) const { // the smaller first: where two lines meet, the bigger river's is drawn
        std::vector<int32_t> v; for (int32_t q = 0; q < (int32_t)all.size(); ++q) if (all[q].moves() && ground[q].x0 <= x1 && ground[q].x1 >= x0 && ground[q].y0 <= y1 && ground[q].y1 >= y0) v.push_back(q); return v;
    }
    bool covers(const Result& r, const Rect& a) const;
    bool need(int64_t x0, int64_t y0, int64_t x1, int64_t y1); // works what touches these nodes and is not there yet
};

struct FineErosion {
    static constexpr int kCell = 10, kMargin = 5000; // m; a unit must lie inside the box and this margin
    enum : uint8_t { kLand = 0, kHeld = 1, kOut = 2 };
    FineSettings s;
    uint64_t seed = 0; int threads = 1; bool backwards = false;
    int64_t i0 = 0, j0 = 0; int W = 0, D = 0; // the window, nodes
    int bx = 0, by = 0, bw = 0, bh = 0;       // the box in it
    int fx = 0, fy = 0, fw = 0, fh = 0;       // the finished ground, closing sweeps and all: the box; pond() grows it
    FineInputs in;
    std::vector<int32_t> top; // mm: the highest each node may get
    std::vector<int32_t> first, h, level, label, area, sed, lakes, rim; // level: of outlets; rim: 1/1000 node to a river's edge, 0: none near
    std::vector<uint8_t> type;
    Field lift;                               // rules 1 and 3: mm in the run, 25 m nodes
    struct Unit { int32_t label; int x0, y0, x1, y1; size_t nodes; uint64_t hash; bool cutOff; bool quickSweeps = false; int64_t draws[6] = {}; };
    std::vector<Unit> units;
    // The joined stage: the river, the label of its unit, the nodes under the first line, and what comes in from above.
    Lakes standing; // of the record
    MovingRiver river; int32_t mine_ = -1; std::vector<uint8_t> wet0, moved, side, feeds; std::vector<std::pair<int32_t, int64_t>> inflow; // moved: 1 where course10 drew the reach that moves now, outside its unit; side: 1 on a side river's drawn channel in it; feeds: 1 on a drawn channel held outside the work whose water comes into the unit
    struct Left { int32_t g; uint8_t type; int32_t level; }; std::vector<Left> left; // its channel at the end
    std::vector<std::pair<int32_t, int32_t>> steps; // the side rivers' diagonal steps, from node to node down the stream
    struct Corners { size_t nodes = 0, stay = 0, otherWater = 0, stayOwn = 0, stayLake = 0, stayDry = 0, stayBank = 0; int32_t most = 0; int64_t steep = 0, was = 0, x = 0, y = 0; std::vector<int32_t> at; std::vector<std::array<int32_t, 3>> stepAt; } worn; // wearCorners: nodes; steps left as they were, by reason (own/wet node, lake, dry ground beside, low bank of a higher node, otherWater); mm; the steepest side up from one, permille, after and before, and where; stepAt: (e, c, r) of each worn node
    double tRiver = 0;
    std::vector<std::pair<int64_t, int64_t>> joins; // m: where each side river of the reach leaves its last drawn piece
    double wall = 0, tLabels = 0, tClose = 0; // wall s
    double cpu[5] = {};           // thread s: inputs, flood, route and sum, cut, slides
    size_t worked = 0;            // nodes of the units worked on

    int32_t only = -1; int edge = kMargin / kCell; // one reach of the book, worked by itself; the window's margin round the box, nodes
    std::vector<int32_t> nearD_, half_, was_, shut_; // river 2: per node, of the reaches pasted in

    static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
    static double mine() { timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t); return t.tv_sec + t.tv_nsec * 1e-9; }
    static uint64_t mix(uint64_t v, int64_t a) { v = (v ^ (uint64_t)a) * 1099511628211ull; return v ^ (v >> 29); }

    // For every 25 m node the river piece it drains into: the index of the piece's last node; or where its water ends.
    static std::vector<int32_t> Pieces(const Field& A, const Field& dn) { return RiverPieces(A, dn); }

    bool load(const FineInputs& from, const Config& cfg) { // the box of the settings
        const int n = s.box / kCell + 1;
        return load(from, FloorDiv(s.atX - s.box / 2, kCell), FloorDiv(s.atY - s.box / 2, kCell), n, n, cfg.seed, cfg.threads);
    }
    bool load(const FineInputs& from, int64_t boxI, int64_t boxJ, int w, int d, uint64_t seed_, int threads_) {
        const double t0 = now();
        seed = seed_; threads = threads_; in = from;
        const Field &H = *in.H, &Wa = *in.Wa, &A = *in.A, &dn = *in.dn, &L = *in.L;
        bw = w; bh = d; bx = by = edge; W = bw + 2 * bx; D = bh + 2 * by; i0 = boxI - bx; j0 = boxJ - by;
        if (s.river) standing = Lakes::Of(dn, L, in.all->fields.at("rivers25.height"));
        const std::vector<int32_t> piece = RiverPieces(A, dn, s.river ? &standing : nullptr);
        if (s.river == 1 && !(whole() && fit(piece))) return false;
        if (s.river == 2 && (!s.sides || !in.book || (only < 0 && !in.book->need(i0, j0, i0 + W - 1, j0 + D - 1)))) return false;
        const size_t N = (size_t)W * D;
        if (s.rule & 1) balance();
        first.assign(N, 0); level.assign(N, 0); label.assign(N, 0); area.assign(N, 0); sed.assign(N, 0); lakes.assign(N, 0); rim.assign(N, 0); type.assign(N, kLand);
        std::vector<int32_t> near(N);
        ParallelCells(N, threads, [&](size_t c) {
            const int64_t i = i0 + (int64_t)(c % W), j = j0 + (int64_t)(c / W), a = FloorDiv(i * kCell + 12, 25), b = FloorDiv(j * kCell + 12, 25);
            first[c] = H.at(i, j);
            near[c] = piece[(size_t)std::clamp<int64_t>(b - A.j0, 0, A.h - 1) * A.w + std::clamp<int64_t>(a - A.i0, 0, A.w - 1)];
            const int32_t lake = L.at(a, b);
            if (Wa.at(i, j) < 0) { type[c] = kOut; level[c] = first[c] + in.De->at(i, j); }
            else if (s.edge) rim[c] = Rim(Wa.at(i, j) / 10);
            if (lake >= 500) { type[c] = kOut; level[c] = std::max(first[c], FineInputs::Read(H, a * 25, b * 25) + lake); lakes[c] = lake; }
            if (s.river && lake >= 500 && a >= A.i0 && b >= A.j0 && a < A.i0 + A.w && b < A.j0 + A.h) { // a lake that ends reaches has one level
                const int32_t e = standing.ends((b - A.j0) * A.w + a - A.i0); if (e >= 0) level[c] = std::max(first[c], standing.level[e]);
            }
            if (first[c] <= 0) { type[c] = kOut; level[c] = 0; }
            if (past(i, j)) { type[c] = kOut; level[c] = first[c]; } // no ground there
        });
        if (s.river == 1 && !take(piece, near)) return false;
        if (s.river == 2) takeAll(near);
        h = first; top.assign(N, INT32_MAX); if (s.cap) for (size_t c = 0; c < N; ++c) top[c] = first[c] + s.cap;
        // Labels: the start ground is flooded once at 10 m, and a node belongs to the river piece of the channel, lake or sea its
        // own water gets to. So no unit shuts a hollow in. (Labels handed down from the 25 m drainage did: the hollow silted up
        // to the unit's rim, by as much as 78 m.) The filled heights and the steepest way down them are one set only, whatever
        // the window; what the window's edge spoils lies in units that reach over it.
        {
            std::vector<int32_t> fill(N), fifo(N), order(N); std::vector<uint8_t> seen(N, 0); RadixQueue q; size_t n = 0, head = 0, tail = 0;
            for (size_t c = 0; c < N; ++c) { label[c] = near[c]; if (type[c] == kOut) { fill[c] = level[c]; seen[c] = 1; q.push(level[c], (int32_t)c); } }
            while (head < tail || !q.empty()) {
                int32_t c; if (head < tail && (q.empty() || fill[fifo[head]] <= q.top())) c = fifo[head++]; else c = q.pop();
                order[n++] = c; const int x = c % W, y = c / W;
                for (int k = 0; k < 8; ++k) {
                    const int u = x + kDx[k], v = y + kDy[k]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                    const size_t o = (size_t)v * W + u; if (seen[o]) continue;
                    seen[o] = 1;
                    if (first[o] <= fill[c] + 1) { fill[o] = fill[c] + 1; fifo[tail++] = (int32_t)o; } else { fill[o] = first[o]; q.push(first[o], (int32_t)o); }
                }
            }
            for (size_t i = 0; i < n; ++i) {
                const int32_t c = order[i]; if (type[c] == kOut) continue;
                const int x = c % W, y = c / W; int64_t best = 0; int32_t to = c;
                for (int k = 0; k < 8; ++k) {
                    const int u = x + kDx[k], v = y + kDy[k]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                    const int32_t o = v * W + u; const int64_t f = ((int64_t)fill[c] - fill[o]) * (k < 4 ? 1414 : 1000); if (f > best) { best = f; to = o; }
                }
                label[c] = label[to]; // lower, so its own is known
            }
        }
        std::vector<uint8_t> t2(type);
        ParallelCells(N, threads, [&](size_t c) {
            if (type[c] == kOut) return;
            const int x = (int)(c % W), y = (int)(c / W);
            for (int q = 0; q < 8; ++q) {
                const int u = x + kDx[q], v = y + kDy[q]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                const size_t o = (size_t)v * W + u; if (type[o] != kOut && label[o] != label[c]) t2[c] = kHeld;
            }
        });
        type.swap(t2);
        fx = bx; fy = by; fw = bw; fh = bh;
        gather();
        tLabels = now() - t0;
        return true;
    }
    // Adds the units that touch the finished ground or the ring the closing pass reads, the largest first.
    void gather() {
        std::map<int32_t, Unit> found;
        const int ring = closeRing() + 1;
        for (int y = fy - ring; y < fy + fh + ring; ++y) for (int x = fx - ring; x < fx + fw + ring; ++x) { const size_t c = (size_t)y * W + x; if (type[c] != kOut) found[label[c]] = { label[c], W, D, -1, -1, 0, 0, false, {} }; }
        for (const Unit& u : units) found.erase(u.label);
        if (only >= 0) for (auto it = found.begin(); it != found.end();) it = it->first != mine_ ? found.erase(it) : std::next(it);
        for (int y = 0; y < D; ++y) for (int x = 0; x < W; ++x) {
            // The reach's own channel counts for the rectangle: its end can lie two nodes and more past the last dry ground, and was left out of the work.
            const size_t c = (size_t)y * W + x; const bool bed = mine_ >= 0 && type[c] == kOut && label[c] == mine_ && wet0[c]; if (type[c] == kOut && !bed) continue;
            auto it = found.find(label[c]); if (it == found.end()) continue;
            Unit& u = it->second; u.x0 = std::min(u.x0, x); u.x1 = std::max(u.x1, x); u.y0 = std::min(u.y0, y); u.y1 = std::max(u.y1, y); u.nodes += !bed;
            if (!x || !y || x == W - 1 || y == D - 1) u.cutOff = true;
        }
        const size_t from = units.size();
        for (const auto& [l, u] : found) { units.push_back(u); worked += u.nodes; }
        std::sort(units.begin() + (ptrdiff_t)from, units.end(), [](const Unit& a, const Unit& b) { return a.nodes != b.nodes ? a.nodes > b.nodes : a.label < b.label; });
        if (backwards) std::reverse(units.begin() + (ptrdiff_t)from, units.end());
    }
    // The 25 m solve's own balance: ground that keeps its height rises as fast as it is cut. Its cut at a node, with the
    // node's slope and flow, for this pass's K dt; then the mean over 9 x 9 nodes twice, so that one steep link does not count.
    void balance() {
        const Field &A = *in.A, &dn = *in.dn, &L = *in.L;
        auto ground = [&](int64_t i, int64_t j) { return FineInputs::Read(*in.H, i * 25, j * 25); };
        constexpr int R = 4;
        lift = Field{}; lift.cell = 25; lift.i0 = FloorDiv(i0 * kCell, 25) - 4; lift.j0 = FloorDiv(j0 * kCell, 25) - 4; lift.w = W * kCell / 25 + 10; lift.h = D * kCell / 25 + 10;
        const int64_t gi = lift.i0 - 2 * R, gj = lift.j0 - 2 * R; const int w = lift.w + 4 * R, d2 = lift.h + 4 * R;
        std::vector<int64_t> v((size_t)w * d2, 0), t(v.size(), 0);
        ParallelCells(v.size(), threads, [&](size_t c) {
            const int64_t i = gi + (int64_t)(c % w), j = gj + (int64_t)(c / w); const int32_t d = dn.at(i, j);
            const int32_t z = ground(i, j); if (d < 0 || z <= 0 || L.at(i, j) > 0) return;
            const int64_t fall = std::max<int64_t>(0, (int64_t)z - ground(i + d % 3 - 1, j + d / 3 - 1)), len = d % 2 ? 25000 : 35355; // odd: straight
            v[c] = fall * s.cut / len * (int64_t)Isqrt((uint64_t)std::max(1, A.at(i, j)) * 1000) * (1300 - RockHard(in.column(i * 25, j * 25), z, 25)) / 1000;
        });
        for (int pass = 0; pass < 2; ++pass) {
            t = v;
            ParallelCells(v.size(), threads, [&](size_t c) {
                const int x = (int)(c % w), y = (int)(c / w); int64_t sum = 0; if (x < R || y < R || x >= w - R || y >= d2 - R) return;
                for (int b = -R; b <= R; ++b) for (int a = -R; a <= R; ++a) sum += t[c + (ptrdiff_t)b * w + a];
                v[c] = sum / ((2 * R + 1) * (2 * R + 1));
            });
        }
        lift.v.resize((size_t)lift.w * lift.h);
        for (int y = 0; y < lift.h; ++y) for (int x = 0; x < lift.w; ++x) lift.v[(size_t)y * lift.w + x] = (int32_t)v[(size_t)(y + 2 * R) * w + x + 2 * R];
    }
    int32_t riseAt(int64_t x, int64_t y) const { return (int32_t)((int64_t)(s.rule & 1 ? lift.spline(x, y) : FineInputs::Read(*in.Up, x, y)) * s.uplift / 100); }
    // Low ground that is shut in, fewer than kPit nodes at or under 0 m: no sea. Taken for the sea, two nodes beside a side river of
    // 60 km2 on seed 1234 swallowed all its water.
    static constexpr size_t kPit = 200;
    static bool Pit(const Field& H, int64_t i, int64_t j) {
        std::vector<std::pair<int64_t, int64_t>> low{ { i, j } };
        for (size_t k = 0; k < low.size(); ++k)
            for (int q = 0; q < 8; ++q) {
                const std::pair<int64_t, int64_t> o{ low[k].first + kDx[q], low[k].second + kDy[q] };
                if (H.at(o.first, o.second) > 0 || std::find(low.begin(), low.end(), o) != low.end()) continue;
                low.push_back(o); if (low.size() >= kPit) return false;
            }
        return true;
    }
    // The reach, whole and from the river's record alone.
    bool whole() {
        river.s = *in.move; river.seed = seed; river.threads = threads;
        if (river.find(*in.all)) return true;
        printf("%s: no reach fits\n", s.name.c_str()); return false;
    }
    // Of the 25 m nodes. part, by piece: 1 on the reach, 2 a side river's lowest; onReach, by node.
    void parts(const std::vector<int32_t>& piece, std::vector<uint8_t>& part, std::vector<uint8_t>& onReach) const {
        const Field &A = *in.A, &dn = *in.dn;
        std::vector<int32_t> nodes; for (const auto& [i, j] : river.chain) nodes.push_back((int32_t)((j - A.j0) * A.w + i - A.i0));
        ReachParts(nodes, piece, A, dn, standing, part, onReach);
    }
    // Widens the window to the reach's whole unit, wherever the box lies in it: a line or a unit that left the window would make the
    // box decide the ground. False: the ground of the stack ends inside the unit.
    static constexpr int kRound = 60; // nodes round the unit's 25 m ground: the 10 m labels, the strip the floods reach and its slides
    bool fit(const std::vector<int32_t>& piece) {
        const Field &A = *in.A, &S = in.all->fields.at("slopes10.height");
        std::vector<uint8_t> part, onReach; parts(piece, part, onReach);
        int64_t x0 = INT64_MAX, y0 = INT64_MAX, x1 = INT64_MIN, y1 = INT64_MIN;
        for (size_t c = 0; c < piece.size(); ++c) if (part[piece[c]]) {
            const int64_t i = FloorDiv((A.i0 + (int64_t)(c % A.w)) * 25, kCell), j = FloorDiv((A.j0 + (int64_t)(c / A.w)) * 25, kCell);
            x0 = std::min(x0, i); x1 = std::max(x1, i); y0 = std::min(y0, j); y1 = std::max(y1, j);
        }
        x0 -= kRound; y0 -= kRound; x1 += kRound; y1 += kRound;
        for (const Field* f : { in.H, &S })
            if (std::max(x0, FloorDiv(in.world.x0, kCell)) < f->i0 || std::max(y0, FloorDiv(in.world.y0, kCell)) < f->j0 || std::min(x1, FloorDiv(in.world.x1, kCell)) > f->i0 + f->w || std::min(y1, FloorDiv(in.world.y1, kCell)) > f->j0 + f->h) {
                printf("%s: the reach's ground, %lld %lld to %lld %lld m, reaches over the ground built, %lld %lld to %lld %lld m\n", s.name.c_str(), (long long)x0 * 10, (long long)y0 * 10, (long long)x1 * 10, (long long)y1 * 10,
                       (long long)f->i0 * 10, (long long)f->j0 * 10, (long long)(f->i0 + f->w - 1) * 10, (long long)(f->j0 + f->h - 1) * 10);
                return false;
            }
        const int64_t i1 = std::max(i0 + W - 1, x1), j1 = std::max(j0 + D - 1, y1), left = std::max<int64_t>(0, i0 - x0), low = std::max<int64_t>(0, j0 - y0);
        i0 -= left; j0 -= low; bx += (int)left; by += (int)low; W = (int)(i1 - i0) + 1; D = (int)(j1 - j0) + 1;
        return true;
    }
    // A node past the world's edge: no ground. Its water level is held, and it stays so where a reach's label goes on past the edge.
    bool past(int64_t i, int64_t j) const { return i * kCell < in.world.x0 || j * kCell < in.world.y0 || i * kCell > in.world.x1 || j * kCell > in.world.y1; }
    // `feeds`, from the record alone. ours: the 25 m nodes whose water the reach's unit takes; line: of a node on another reach's line,
    // the 25 m node that line ends at, else -1.
    template <class Near, class Ours, class Line> void feeders(Near&& nearest, Ours&& ours, Line&& line) {
        const Field &A = *in.A, &dn = *in.dn; std::vector<int8_t> into(A.v.size(), -1); std::vector<size_t> path;
        for (size_t c = 0; c < into.size(); ++c) if (A.v[c] >= 1000 && into[c] < 0) {
            path.clear(); size_t o = c; int8_t v = 0;
            for (;;) {
                if (into[o] >= 0) { v = into[o]; break; }
                path.push_back(o); if (ours(o)) { v = 1; break; }
                into[o] = 0; // no way round in circles
                const int32_t d = dn.v[o]; if (d < 0) break; const int x = (int)(o % A.w) + d % 3 - 1, y = (int)(o / A.w) + d / 3 - 1; if (x < 0 || y < 0 || x >= A.w || y >= A.h) break;
                o = (size_t)y * A.w + x;
            }
            for (size_t q : path) into[q] = v;
        }
        feeds.assign(type.size(), 0);
        ParallelCells(type.size(), threads, [&](size_t c) {
            const int64_t i = i0 + (int64_t)(c % W), j = j0 + (int64_t)(c / W); if (type[c] != kOut || first[c] <= 0 || past(i, j)) return;
            if (wet0[c]) { const int64_t e = line(c); feeds[c] = e >= 0 && into[(size_t)e] == 1; return; }
            if (in.Wa->at(i, j) >= 0 || lakes[c]) return;
            const size_t to = nearest(i, j); feeds[c] = to != SIZE_MAX && into[to] == 1;
        });
    }
    // The joined stage: the reach's ground becomes one unit, `near` and `type` say so before the labels are drawn.
    bool take(const std::vector<int32_t>& piece, std::vector<int32_t>& near) {
        const Field &A = *in.A, &dn = *in.dn, &S = in.all->fields.at("slopes10.height");
        auto at = [&](int64_t i, int64_t j) { return (size_t)std::clamp<int64_t>(j - A.j0, 0, A.h - 1) * A.w + std::clamp<int64_t>(i - A.i0, 0, A.w - 1); };
        auto next = [&](size_t c) -> int64_t { const int32_t d = dn.v[c]; if (d < 0) return -1; const int x = (int)(c % A.w) + d % 3 - 1, y = (int)(c / A.w) + d / 3 - 1; return x < 0 || y < 0 || x >= A.w || y >= A.h ? -1 : (int64_t)y * A.w + x; };
        std::vector<uint8_t> part, onReach; parts(piece, part, onReach);
        for (size_t c = 0; c < piece.size() && mine_ < 0; ++c) if (part[piece[c]]) mine_ = piece[c];
        river.place(i0, j0, W, D); river.draw();
        auto nearest = [&](int64_t i, int64_t j) { // the river node of 1 km2 and more nearest to a cell, within 100 m
            const int64_t a = FloorDiv(i * kCell + 12, 25), b = FloorDiv(j * kCell + 12, 25); int64_t best = INT64_MAX; size_t to = SIZE_MAX;
            for (int64_t y = b - 4; y <= b + 4; ++y) for (int64_t x = a - 4; x <= a + 4; ++x) {
                const size_t o = at(x, y); if (A.v[o] < 1000) continue;
                const int64_t dx = x * 25 - i * kCell, dy = y * 25 - j * kCell, d = dx * dx + dy * dy; if (d < best) { best = d; to = o; }
            }
            return to;
        };
        wet0.assign(near.size(), 0); moved.assign(near.size(), 0);
        side.assign(near.size(), 0);
        ParallelCells(near.size(), threads, [&](size_t c) {
            const int64_t i = i0 + (int64_t)(c % W), j = j0 + (int64_t)(c / W);
            // A drawn channel's bed under 0 with its water over 0 is a river's, not the sea: held at 0, the old bed near a mouth stood as a chain
            // of sinks beside the river, and the ground between went down to 1.8 m under the river's level.
            const bool deep = first[c] <= 0 && in.Wa->at(i, j) < 0 && first[c] + in.De->at(i, j) > 0 && S.at(i, j) > 0 && !past(i, j);
            if (deep && part[near[c]]) level[c] = first[c] + in.De->at(i, j);
            if (part[near[c]] && past(i, j)) near[c] = mine_;
            else if (part[near[c]]) {
                near[c] = mine_;
                if (first[c] > 0 && lakes[c]) { lakes[c] = 0; type[c] = kLand; first[c] = S.at(i, j); } // the 25 m ground's ponds: silt and draws deal with them
                bool stays = first[c] <= 0 && !deep && !(s.sides && Pit(*in.H, i, j));
                if (s.sides && first[c] <= 0 && !stays && !deep) type[c] = kLand;
                if (type[c] == kOut && !stays) { // the drawn channel: only that of the main river above and below the reach stays
                    const size_t to = nearest(i, j);
                    stays = to != SIZE_MAX && !onReach[to] && (s.sides ? part[piece[to]] != 2 : part[piece[to]] == 1);
                    // a side river keeps its bed: on the 25 m ground it lay dry from there to where its water was let in again
                    if (s.sides && !stays && to != SIZE_MAX && !onReach[to]) { side[c] = 1; type[c] = kLand; }
                }
                if (!stays && !side[c]) { type[c] = kLand; first[c] = S.at(i, j); }
            }
            else if (in.Wa->at(i, j) < 0) {
                const size_t to = nearest(i, j); moved[c] = to != SIZE_MAX && onReach[to]; if (deep && moved[c]) level[c] = first[c] + in.De->at(i, j); // (other units are worked against the still river elsewhere too)
                // the same channel just outside the unit's ground: where it is drawn and where the pass works on it goes by the river nodes, so it changes over once
                if (s.sides && !past(i, j) && first[c] > 0 && !lakes[c] && to != SIZE_MAX && !onReach[to] && part[piece[to]] == 2) { side[c] = 1; near[c] = mine_; type[c] = kLand; }
            }
            if (river.wet(c)) { wet0[c] = 1; side[c] = 0; near[c] = mine_; type[c] = kOut; level[c] = river.nearZ[c]; first[c] = S.at(i, j); }
        });
        // A side river's water comes in where its drawn channel enters the pass's ground: the node of it beside higher drawn water,
        // the one nearest to half way from the river's last node outside to the next one.
        std::vector<int32_t> entries;
        for (size_t c = 0; c < near.size(); ++c) if (side[c]) {
            const int x = (int)(c % W), y = (int)(c / W);
            for (int q = 0; q < 8; ++q) {
                const int u = x + kDx[q], v = y + kDy[q]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                const size_t o = (size_t)v * W + u; if (!side[o] && type[o] == kOut && level[o] > first[c]) { entries.push_back((int32_t)c); break; }
            }
        }
        for (size_t c = 0; c < piece.size(); ++c) if (A.v[c] >= 1000 && !part[piece[c]]) {
            int64_t o = next(c); if (o < 0 || !part[piece[o]]) continue;
            const int64_t cx = (A.i0 + (int64_t)(c % A.w)) * 25, cy = (A.j0 + (int64_t)(c / A.w)) * 25;
            joins.push_back({ cx, cy });
            const int64_t px = (cx + (A.i0 + (int64_t)(o % A.w)) * 25) / 2, py = (cy + (A.j0 + (int64_t)(o / A.w)) * 25) / 2;
            int64_t best = 100 * 100; int32_t to = -1;
            for (int32_t e : entries) { const int64_t dx = (i0 + e % W) * kCell - px, dy = (j0 + e / W) * kCell - py, d = dx * dx + dy * dy; if (d < best || (d == best && to >= 0 && first[e] < first[to])) { best = d; to = e; } }
            if (!s.sides || to < 0) { // no drawn channel there: a little way down the 25 m river, clear of the channel it comes from
                for (int k = 0; k < 3; ++k) { const int64_t q = next(o); if (q >= 0 && part[piece[q]] && !onReach[q]) o = q; }
                const int64_t x = FloorDiv((A.i0 + o % A.w) * 25 + 5, kCell) - i0, y = FloorDiv((A.j0 + o / A.w) * 25 + 5, kCell) - j0;
                if (x >= 0 && y >= 0 && x < W && y < D) to = (int32_t)(y * W + x);
            }
            if (to >= 0) inflow.push_back({ to, (int64_t)A.v[c] * 1000 });
        }
        if (s.mouths && s.sides) feeders(nearest, [&](size_t o) { return onReach[o] || part[piece[o]] == 2; }, [](size_t) { return (int64_t)-1; });
        return true;
    }
    // The same for all reaches that touch the window: every one's first line is drawn, so that the labels are the record's in any window.
    // `only`: that one is to be worked here, and gets its side rivers' water.
    void takeAll(std::vector<int32_t>& near) {
        const ReachBook& b = *in.book; const Field &A = *in.A, &dn = *in.dn, &S = (only >= 0 ? b.from : in.all)->fields.at("slopes10.height");
        auto at = [&](int64_t i, int64_t j) { return (size_t)std::clamp<int64_t>(j - A.j0, 0, A.h - 1) * A.w + std::clamp<int64_t>(i - A.i0, 0, A.w - 1); };
        auto nearest = [&](int64_t i, int64_t j) { // as in take()
            const int64_t a = FloorDiv(i * kCell + 12, 25), e = FloorDiv(j * kCell + 12, 25); int64_t best = INT64_MAX; size_t to = SIZE_MAX;
            for (int64_t y = e - 4; y <= e + 4; ++y) for (int64_t x = a - 4; x <= a + 4; ++x) {
                const size_t o = at(x, y); if (A.v[o] < 1000) continue;
                const int64_t dx = x * 25 - i * kCell, dy = y * 25 - j * kCell, d = dx * dx + dy * dy; if (d < best) { best = d; to = o; }
            }
            return to;
        };
        const size_t N = near.size(); wet0.assign(N, 0); moved.assign(N, 0); side.assign(N, 0);
        ParallelCells(N, threads, [&](size_t c) {
            const int64_t i = i0 + (int64_t)(c % W), j = j0 + (int64_t)(c / W); const int32_t own = b.owner[near[c]]; const bool drawn = in.Wa->at(i, j) < 0;
            const size_t to = drawn || (own >= 0 && type[c] == kOut) ? nearest(i, j) : SIZE_MAX;
            const bool on = to != SIZE_MAX && b.on[to] >= 0; const int32_t enters = to != SIZE_MAX && !on && b.part[b.piece[to]] == 2 ? b.owner[b.piece[to]] : -1;
            if (drawn) moved[c] = on;
            if (own >= 0) {
                near[c] = b.label[own];
                if (past(i, j)) return;
                if (first[c] > 0 && lakes[c]) { lakes[c] = 0; type[c] = kLand; first[c] = S.at(i, j); }
                bool stays = first[c] <= 0 && !Pit(*in.H, i, j);
                if (first[c] <= 0 && !stays) type[c] = kLand;
                if (type[c] == kOut && !stays) {
                    stays = to != SIZE_MAX && !on && enters < 0;
                    if (enters >= 0) { side[c] = 1; type[c] = kLand; near[c] = b.label[enters]; }
                }
                if (!stays && !side[c]) { type[c] = kLand; first[c] = S.at(i, j); }
            } else if (drawn && !past(i, j) && first[c] > 0 && !lakes[c] && enters >= 0) { side[c] = 1; near[c] = b.label[enters]; type[c] = kLand; }
        });
        for (int32_t q : b.touch(i0, j0, i0 + W - 1, j0 + D - 1)) {
            const auto had = b.done.find(q); MovingRiver v = only < 0 ? had->second.start : b.lines.at(q);
            v.i0 = i0; v.j0 = j0; v.W = W; v.D = D; for (auto* g : { &v.nearD, &v.nearZ, &v.nearHalf, &v.nearDeep }) g->assign(N, 0);
            v.draw();
            ParallelCells(N, threads, [&](size_t c) { if (v.wet(c)) { wet0[c] = 1; side[c] = 0; near[c] = b.label[q]; type[c] = kOut; level[c] = v.nearZ[c]; first[c] = S.at(i0 + (int64_t)(c % W), j0 + (int64_t)(c / W)); } });
        }
        if (only < 0) { for (auto* v : { &half_, &was_, &shut_ }) v->assign(N, 0); nearD_.assign(N, INT32_MAX); return; }
        mine_ = b.label[only]; river = b.lines.at(only); river.threads = threads;
        auto next = [&](size_t c) -> int64_t { const int32_t d = dn.v[c]; if (d < 0) return -1; const int x = (int)(c % A.w) + d % 3 - 1, y = (int)(c / A.w) + d / 3 - 1; return x < 0 || y < 0 || x >= A.w || y >= A.h ? -1 : (int64_t)y * A.w + x; };
        auto ours = [&](size_t c) { return b.owner[b.piece[c]] == only; };
        std::vector<int32_t> entries; // side rivers' water: as in take()
        for (size_t c = 0; c < N; ++c) if (side[c] && near[c] == mine_) {
            const int x = (int)(c % W), y = (int)(c / W);
            for (int q = 0; q < 8; ++q) {
                const int u = x + kDx[q], v = y + kDy[q]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                const size_t o = (size_t)v * W + u; if (!side[o] && type[o] == kOut && level[o] > first[c]) { entries.push_back((int32_t)c); break; }
            }
        }
        for (size_t c = 0; c < b.piece.size(); ++c) if (A.v[c] >= 1000 && !ours(c)) {
            int64_t o = next(c); if (o < 0 || !ours((size_t)o)) continue;
            const int64_t px = ((A.i0 + (int64_t)(c % A.w)) * 25 + (A.i0 + o % A.w) * 25) / 2, py = ((A.j0 + (int64_t)(c / A.w)) * 25 + (A.j0 + o / A.w) * 25) / 2;
            int64_t best = 100 * 100; int32_t to = -1;
            for (int32_t e : entries) { const int64_t dx = (i0 + e % W) * kCell - px, dy = (j0 + e / W) * kCell - py, d = dx * dx + dy * dy; if (d < best || (d == best && to >= 0 && first[e] < first[to])) { best = d; to = e; } }
            if (to < 0) {
                for (int k = 0; k < 3; ++k) { const int64_t q = next((size_t)o); if (q >= 0 && ours((size_t)q) && b.on[(size_t)q] != only) o = q; }
                const int64_t x = FloorDiv((A.i0 + o % A.w) * 25 + 5, kCell) - i0, y = FloorDiv((A.j0 + o / A.w) * 25 + 5, kCell) - j0;
                if (x >= 0 && y >= 0 && x < W && y < D) to = (int32_t)(y * W + x);
            }
            if (to >= 0) inflow.push_back({ to, (int64_t)A.v[c] * 1000 });
        }
        if (s.mouths) {
            std::map<int32_t, int64_t> tail; for (const auto& [q, v] : b.lines) if (q != only) tail[b.label[q]] = b.all[q].nodes.back();
            feeders(nearest, [&](size_t o) { return b.on[o] == only || (b.part[b.piece[o]] == 2 && ours(o)); }, [&](size_t c) { const auto f = tail.find(near[c]); return f == tail.end() ? (int64_t)-1 : f->second; });
        }
    }
    const WorkedReach* pasted(int32_t l) const { if (s.river == 2 && only < 0) for (const auto& [q, w] : in.book->done) if (w.label == l) return &w; return nullptr; }
    void paste(Unit& u, const WorkedReach& b) {
        u.hash = b.hash; u.cutOff = b.cutOff;
        for (size_t k = 0; k < b.in.size(); ++k) if (b.in[k]) {
            const int64_t x = b.i0 + (int64_t)(k % b.W) - i0, y = b.j0 + (int64_t)(k / b.W) - j0; if (x < 0 || y < 0 || x >= W || y >= D) continue;
            const size_t g = (size_t)(y * W + x); if (label[g] != b.label) continue;
            h[g] = b.h[k]; sed[g] = b.sed[k]; top[g] = b.top[k]; rim[g] = b.rim[k]; area[g] = b.area[k]; left.push_back({ (int32_t)g, b.type[k], b.level[k] });
            nearD_[g] = b.nearD[k]; half_[g] = b.half[k]; was_[g] = b.was[k]; shut_[g] = b.shut[k];
        }
        auto here = [&](int32_t k) { const int64_t x = b.i0 + k % b.W - i0, y = b.j0 + k / b.W - j0; return x < 0 || y < 0 || x >= W || y >= D ? -1 : (int32_t)(y * W + x); };
        for (const auto& [from, to] : b.steps) if (const int32_t c = here(from), o = here(to); c >= 0 && o >= 0) steps.push_back({ c, o });
    }
    // Finished nodes, with the ring the closing sweeps read, that this window and a reach's own do not give to the same unit. Must be 0.
    size_t strays() const {
        size_t n = 0; const int ring = closeRing() + 1;
        if (s.river == 2) for (const auto& [q, b] : in.book->done) for (int y = std::max(0, fy - ring); y < std::min(D, fy + fh + ring); ++y) for (int x = std::max(0, fx - ring); x < std::min(W, fx + fw + ring); ++x) {
            const int64_t u = i0 + x - b.i0, v = j0 + y - b.j0; n += (label[(size_t)y * W + x] == b.label && (raw.type[(size_t)y * W + x] != kOut || wet0[(size_t)y * W + x])) != (u >= 0 && v >= 0 && u < b.W && v < b.D && b.in[(size_t)(v * b.W + u)]);
        }
        return n;
    }
    static constexpr int kDx[8] = { 1, -1, 0, 0, 1, -1, 1, -1 }, kDy[8] = { 0, 0, 1, -1, 1, 1, -1, -1 };

    // What the rock of node c is at height z.
    // face: mm of height from neighbour to neighbour. On steep ground a node is as hard as the beds between them (see
    // layers_slopes.h): with a fixed 4 m of beds soft nodes sank alone.
    int32_t hardAt(const Column& k, int32_t z, int64_t face = 0) const {
        if (s.plain && Massive(k, z) < 0) return Broken(k, 380);
        return RockHard(k, z, (int)std::max<int64_t>(s.span, face / 200));
    }
    int32_t hardAt(const QuickRock& q, const Column& k, int32_t z, int32_t face) const { // the same, cheaper
        return s.plain ? hardAt(k, z, face) : q.at(k, z, std::max(s.span, face / 200));
    }
    static int32_t Rim(int64_t e) { return e > 1500 ? 0 : (int32_t)std::max<int64_t>(100, e); } // a metre at least
    static int64_t Stand(int32_t hard, int32_t loose) { return kCell * (loose > 500 ? 600 : 450 + (int64_t)hard * 16 / 10); } // mm over one node
    int64_t creepOf(int32_t hard, int32_t loose, int sweeps) const { return (1200 - (int64_t)(loose > 500 ? 100 : hard)) * s.creep * 64 / (1000 * (int64_t)std::max(1, sweeps)); } // 1/65536 per sweep

    // One unit from the start ground to the end, by one thread.
    void work(Unit& u, double (&t)[5]) {
        double t0 = mine();
        const int X = u.x0 - 1, Y = u.y0 - 1, w = u.x1 - u.x0 + 3, d = u.y1 - u.y0 + 3; // a ring of one node round it
        const size_t N = (size_t)w * d;
        MovingRiver* mover = s.river && u.label == mine_ ? &river : nullptr;
        enum : uint8_t { kNone = 9 };
        std::vector<uint8_t> ty(N, kNone);
        const size_t M = N + kSweepPad; // the sweeps' fields: see fine_sweep.h
        std::vector<int32_t> z(M, 0), z2, lo(M, 0), hard(N, 0), up(N, 0), own(N, 0), fill(N, 0), cells, free_, seeds, order, rm(N, 0), stand(M, 0), crp(M, 0), tp(M, INT32_MAX); // stand, crp: of the ROCK
        std::vector<double> soil(M, 0); const int32_t soilStand = (int32_t)Stand(0, INT32_MAX); // the loose ground's creep and stand
        std::vector<Column> col(N); std::vector<QuickRock> rock(N);
        std::vector<int32_t> ox(N), oy(N);
        for (int y = 0; y < d; ++y) for (int x = 0; x < w; ++x) {
            const int gx = X + x, gy = Y + y; if (gx < 0 || gy < 0 || gx >= W || gy >= D) continue;
            const size_t c = (size_t)y * w + x, g = (size_t)gy * W + gx;
            int64_t a, b; NodeSpot(i0 + gx, j0 + gy, kCell, 400, seed, a, b);
            ox[c] = (int32_t)(a * 1000 / kCell); oy[c] = (int32_t)(b * 1000 / kCell);
            const bool moves = mover && wet0[g] && label[g] == u.label; // another reach's line is an outlet like any drawn river
            if (type[g] == kOut && !moves) { ty[c] = kOut; z[c] = level[g]; }
            else if (label[g] == u.label) {
                ty[c] = type[g] == kHeld && s.hold ? kHeld : kLand; z[c] = first[g]; tp[c] = top[g]; rm[c] = rim[g];
                const int64_t px = (i0 + gx) * kCell, py = (j0 + gy) * kCell;
                up[c] = riseAt(px, py); own[c] = kCell * kCell * FineInputs::Read(*in.Ra, px, py) / 1000;
                col[c] = in.column(px, py); rock[c] = QuickRock(col[c]);
                cells.push_back((int32_t)c); if (ty[c] == kLand) free_.push_back((int32_t)c);
            }
        }
        const int nb[8] = { 1, -1, w, -w, w + 1, w - 1, -w + 1, -w - 1 };
        // per link: its length (1/1000 node, between the shifted nodes) and the weight its fall counts with
        std::vector<int32_t> len(N * 8, 0), wt(N * 8, 0);
        std::vector<uint8_t> feed(N, 0); std::vector<int32_t> feedAt; constexpr int32_t kNoWay = INT32_MAX / 2; // held channels that bring water in: the ground's water does not leave by them
        if (mover && !feeds.empty()) for (size_t c = 0; c < N; ++c) if (ty[c] == kOut) { feed[c] = feeds[(size_t)(Y + (int)(c / w)) * W + X + c % w]; if (feed[c]) feedAt.push_back((int32_t)c); }
        std::vector<uint8_t> isSeed(N, 0), bedded(N, 0); // bedded: a side river's channel keeps its level as the river does: the ground's rise is not for it
        if (mover) for (int32_t c : cells) bedded[c] = side[(size_t)(Y + c / w) * W + X + c % w];
        for (int32_t c : cells) for (int k = 0; k < 8; ++k) {
            const int o = c + nb[k]; if (ty[o] == kNone) continue;
            const int64_t vx = kDx[k] * 1000 + ox[o] - ox[c], vy = kDy[k] * 1000 + oy[o] - oy[c];
            len[(size_t)c * 8 + k] = (int32_t)std::max<int64_t>(200, Root40(vx * vx + vy * vy));
            const uint64_t id = ((uint64_t)(i0 + X + c % w) * 0x9e3779b1u) ^ ((uint64_t)(j0 + Y + c / w) << 32);
            wt[(size_t)c * 8 + k] = (int32_t)((256 + (int64_t)(Hash32(seed ^ (id * 8 + k)) & 511)) * 65536 / len[(size_t)c * 8 + k]);
            if (ty[o] == kOut && !isSeed[o] && !feed[o]) { isSeed[o] = 1; seeds.push_back(o); }
        }
        std::vector<int32_t> fixed(seeds), strip; std::vector<std::pair<int32_t, int64_t>> comes;
        if (mover) {
            mover->place(i0 + X, j0 + Y, w, d);
            for (size_t c = 0; c < N; ++c) { const int gx = X + (int)(c % w), gy = Y + (int)(c / w); mover->h[c] = gx < 0 || gy < 0 || gx >= W || gy >= D ? 0 : first[(size_t)gy * W + gx]; }
            if (mover->mouth) { // the sea it ends in: low ground joined to the mouth
                const int64_t m = mover->cellAt(mover->line.back().x, mover->line.back().y); std::vector<int32_t> go;
                auto low = [&](int64_t c) { const int64_t gx = X + c % w, gy = Y + c / w; return gx >= 0 && gy >= 0 && gx < W && gy < D && first[(size_t)gy * W + gx] <= 0; };
                if (m >= 0 && low(m)) { mover->coast.assign(N, 0); mover->coast[m] = 1; go.push_back((int32_t)m); }
                while (!go.empty()) {
                    const int32_t c = go.back(); go.pop_back(); const int x = c % w, y = c / w;
                    for (int k = 0; k < 8; ++k) { const int u = x + kDx[k], v = y + kDy[k]; if (u < 0 || v < 0 || u >= w || v >= d) continue; const int32_t o = v * w + u; if (!mover->coast[o] && low(o)) { mover->coast[o] = 1; go.push_back(o); } }
                }
            }
            if (s.cap) { mover->ease = std::max(1, s.ease); mover->top = tp; mover->gave.assign(N, 0); }
            for (int32_t c : cells) { mover->mask[c] = 1; const int32_t* f = &col[c].bed; for (int k = 0; k < kColumnFields; ++k) mover->col[k][c] = f[k]; }
            for (const auto& [g, a] : inflow) { const int x = g % W - X, y = g / W - Y; if (x >= 0 && y >= 0 && x < w && y < d && mover->mask[(size_t)y * w + x]) comes.push_back({ y * w + x, a }); }
        }
        z2 = z; const std::vector<int32_t> rm0(rm);
        std::vector<int32_t> r1(N, -1), r2(N, -1), l1(N, 0), l2(N, 0), part(N, 0); // receivers, link lengths, the first one's share of 1024
        std::vector<int64_t> ar(N, 0);
        std::vector<uint8_t> seen(N);
        std::vector<int32_t> fifo(N);
        order.resize(N);
        auto faceOf = [&](int32_t c) { auto at = [&](int o) { return (int64_t)(ty[o] == kNone ? z[c] : z[o]); }; return std::max(std::abs(at(c + 1) - at(c - 1)), std::abs(at(c + w) - at(c - w))); };
        const int perStep = std::max(1, s.sweeps / std::max(1, s.steps)), all = perStep * s.steps;
        std::vector<int32_t> creepAt(1201); for (int v = 0; v <= 1200; ++v) creepAt[v] = (int32_t)creepOf(v, 0, all); // by hardness
        std::vector<uint8_t> inner(N, 0); for (int32_t c : cells) inner[c] = ty[c + 1] != kNone && ty[c - 1] != kNone && ty[c + w] != kNone && ty[c - w] != kNone;
        auto refresh = [&] { for (int32_t c : cells) {
            const int32_t at = hardAt(rock[c], col[c], z[c], inner[c] ? std::max(std::abs(z[c + 1] - z[c - 1]), std::abs(z[c + w] - z[c - w])) : (int32_t)faceOf(c));
            hard[c] = at; stand[c] = (int32_t)Stand(at, 0); crp[c] = creepAt[at];
            soil[c] = mover && s.floor && mover->was[c] ? (int32_t)((int64_t)creepAt[100] * mover->s.creep / 100) : creepAt[100]; } }; // creepOf loose ground
        // A side river of the reach's ground: 1 km2 and more. How deep it is, mm, and half its width, dm, by the fall over the next 25 nodes.
        auto runs = [&](int32_t c) { return ty[c] != kOut && ty[c] != kNone && ar[c] >= 1000000 && z[c] > 0; };
        auto deepAt = [&](int32_t c, int64_t* half) -> int32_t {
            int32_t o = c; int64_t way = 0; for (int k = 0; k < 25 && r1[o] >= 0 && runs(r1[o]); ++k) { way += l1[o]; o = r1[o]; }
            const int64_t flow = ar[c] / 1000, asks = RiverWidth() ? RiverShape::Asks(flow, way ? (int64_t)(fill[c] - fill[o]) * 1000000 / (way * kCell) : 6000) : RiverShape::OldHalf(flow), of = RiverWidth() ? RiverShape::Half(asks) : asks;
            if (half) *half = of;
            return (int32_t)(RiverWidth() ? RiverShape::Depth(of, asks) : RiverShape::OldDepth(of));
        };
        // the sweeps' ground: what counts and moves, which columns of a row, and the nodes with water beside them
        const bool quick = !s.plainSweeps && SweepField::Fits(s.bend, (int64_t)creepAt[0] * (mover ? std::max(100, mover->s.creep) : 100) / 100);
        u.quickSweeps = quick;
        std::vector<int32_t> tag, shore, shoreFrom, spanA((size_t)d, w), spanB((size_t)d, 0);
        for (int32_t c : cells) { spanA[c / w] = std::min(spanA[c / w], c % w); spanB[c / w] = std::max(spanB[c / w], c % w + 1); }
        auto ground = [&] {
            tag.assign(M, 0); shore.clear(); shoreFrom.assign((size_t)d + 1, 0);
            for (int32_t c : cells) tag[c] = ty[c] != kOut;
            for (int32_t c : free_) tag[c] = 3;
            for (int32_t c : cells) if (tag[c]) { for (const int o : nb) if (ty[c + o] == kOut) { shore.push_back(c); ++shoreFrom[c / w + 1]; break; } }
            for (int y = 0; y < d; ++y) shoreFrom[y + 1] += shoreFrom[y];
        };
        SweepRows rows(quick ? w : 0); SweepRow given; if (quick) { ground(); given.size(M); }
        auto span = [&](int y, int& a, int& b) { a = w; b = 0; if (y >= 0 && y < d) { a = spanA[y]; b = spanB[y]; } };
        auto wetSide = [&](int y, int32_t* wet, const int32_t* ask) { // see SweepBody
            for (int32_t q = shoreFrom[y]; q < shoreFrom[y + 1]; ++q) {
                const int32_t c = shore[q], asks = ask ? ask[c % w] : 0; if (ask && !asks) continue;
                int64_t fall[8]; for (int k = 0; k < 8; ++k) fall[k] = ty[c + nb[k]] == kOut ? (int64_t)z[c] - z[c + nb[k]] : 0;
                wet[c % w] = WetGives(fall, lo[c], asks, soilStand, (int64_t)soil[c], stand[c], crp[c], s.bend, rm[c]);
            }
        };
        std::vector<int32_t> outs(quick ? 0 : N * 8, 0); // the plain sweep's: what each node gives to its eight
        t[0] += mine() - t0;
        size_t n = 0;
        int64_t start = 0, before = 0, weight = 0, back = 0, gave = 0; // rules 2 and 3, in sums over the unit: the height at the start and a step ago, the field, this step's rise
        for (int32_t c : cells) { start += z[c]; weight += up[c]; }
        before = start;
        int64_t missed = 0, rose = 0; // the joined stage: means in 1/1024 mm
        const std::vector<int32_t> z0(mover ? z : std::vector<int32_t>());
        std::vector<int32_t> floorCells; // dry cells beside the river, made once per step in turn(), for the quick sweeps' floor
        // The river's share of a step, then the ground as the pass sees it: the channel an outlet at the water's level, old
        // beds that lie below it left to the silt.
        auto turn = [&](int step) {
            MovingRiver& m = *mover; const double from = now();
            if (step < s.steps) {
                // the mean height is that of the ground no channel has been on: what the river takes from the hills stays taken
                int64_t gone = 0, all = 0, k = 0; for (int32_t c : cells) if (!m.was[c] && !bedded[c]) { gone += z0[c] - m.h[c] - m.held(c); all += up[c]; ++k; }
                const int64_t miss = gone * 1024 / std::max<int64_t>(1, k), rise = std::max<int64_t>(0, miss + (step ? miss - missed + rose : 0));
                missed = miss; rose = rise; std::fill(m.gave.begin(), m.gave.end(), 0); all = std::max<int64_t>(1, all / std::max<int64_t>(1, k));
                for (int32_t c : cells) m.rise[c] = bedded[c] ? 0 : (int32_t)(rise * up[c] / all / 1024);
                if (m.s.spells) m.inSpells(cells, step, s.steps); // the sums above and `rose` go on as if it had come evenly
                m.riseFrom = m.s.steps * step / s.steps; const int end = m.s.steps * (step + 1) / s.steps; m.riseCount = std::max(1, end - m.riseFrom);
                for (int32_t c : cells) hard[c] = hardAt(col[c], m.h[c]);
                for (m.step = m.riseFrom; m.step < end; ++m.step) {
                    m.advance();
                    // banks fall at the river's pace, near it only; the whole slope follows at the pass's
                    strip.clear(); for (int32_t c : cells) if (m.nearD[c] != INT32_MAX) strip.push_back(c);
                    for (int q = 0; q < 3 * std::max(1, 400 / m.s.steps); ++q) {
                        ParallelCells(strip.size(), threads, [&](size_t a) {
                            const int32_t c = strip[a]; int64_t v = 0;
                            for (int k2 = 0; k2 < 8; ++k2) {
                                const int o = c + nb[k2]; if (!m.mask[o] || m.nearD[o] == INT32_MAX) continue;
                                const bool shore = s.edge && m.wet(o) && !m.wet(c);
                                const int64_t f = (int64_t)m.h[c] - (shore ? std::max(m.h[o], m.nearZ[o]) : m.h[o]);
                                if (f > 0) v -= shore ? shed(f, Stand(hard[c], m.sed[c]), 0, k2, 0, Rim((m.nearD[c] - m.nearHalf[c]) * 10)) : give(f, Stand(hard[c], m.sed[c]), 0, k2); else if (f < 0) v += give(-f, Stand(hard[o], m.sed[o]), 0, k2);
                            }
                            { const int64_t raw = m.under(c, m.h[c] + v); z2[c] = (int32_t)m.floorBeside(c, m.h[c], raw); }
                        });
                        for (int32_t c : strip) { m.sed[c] = std::max(0, m.sed[c] + z2[c] - m.h[c]); m.h[c] = z2[c]; }
                    }
                    m.channel(false);
                    floorCells.clear(); for (int32_t c : cells) if (!m.wet(c) && m.beside(c)) floorCells.push_back(c);
                }
                --m.step;
                if (m.s.spells) for (int32_t c : cells) m.got[c] += s.cap ? m.gave[c] : m.rise[c];
                if (s.cap) { int64_t sum = 0, k2 = 0; for (int32_t c : cells) if (!m.was[c] && !bedded[c]) { sum += m.s.spells ? m.evenNow[c] : m.gave[c]; ++k2; } rose = sum * 1024 / std::max<int64_t>(1, k2); tp = m.top; } // what the cap let through
            }
            seeds = fixed; free_.clear();
            for (int32_t c : cells) {
                const bool wet = m.wet(c), bed = !wet && m.was[c] && m.nearD[c] != INT32_MAX && m.h[c] < m.nearZ[c] + MovingRiver::Bar(m.nearHalf[c]) - 200;
                ty[c] = wet ? kOut : bed ? kHeld : kLand; if (s.edge) rm[c] = !wet && m.nearD[c] != INT32_MAX && m.nearD[c] < m.nearHalf[c] + 150 ? Rim((m.nearD[c] - m.nearHalf[c]) * 10) : rm0[c]; z[c] = z2[c] = wet ? m.nearZ[c] : m.h[c]; lo[c] = m.sed[c];
                if (wet) seeds.push_back(c); else free_.push_back(c);
            }
            tRiver += now() - from;
        };
        for (int step = 0; step <= s.steps; ++step) { // one routing more at the end, for the areas
            if (mover) turn(step);
            t0 = mine();
            // flood: as SolveRivers; or with rises by length, where a node is settled when it is taken out
            std::fill(seen.begin(), seen.end(), 0);
            RadixQueue q; n = 0;
            for (int32_t c : seeds) { fill[c] = z[c]; seen[c] = 1; q.push(z[c], c); }
            for (int32_t c : feedAt) fill[c] = kNoWay;
            if (!s.flat) {
                size_t head = 0, tail = 0;
                for (bool again = true; again;) {
                again = false;
                while (head < tail || !q.empty()) {
                    int32_t c;
                    if (head < tail && (q.empty() || fill[fifo[head]] <= q.top())) c = fifo[head++]; else c = q.pop();
                    order[n++] = c;
                    for (int k = 0; k < 8; ++k) {
                        const int64_t o = (int64_t)c + nb[k]; if (o < 0 || o >= (int64_t)N || seen[o] || ty[o] > kHeld) continue;
                        if (ty[c] == kOut && std::abs((int)(o % w) - (int)(c % w)) > 1) continue;
                        seen[o] = 1;
                        if (z[o] <= fill[c] + 1) { fill[o] = fill[c] + 1; fifo[tail++] = (int32_t)o; } else { fill[o] = z[o]; q.push(z[o], (int32_t)o); }
                    }
                }
                // ground with no other neighbour than such a channel: it has no other way out
                if (!feedAt.empty()) for (int32_t c : free_) if (!seen[c]) for (int k = 0; k < 8; ++k) { const int o = c + nb[k]; if (feed[o] && !seen[o]) { fill[o] = z[o]; seen[o] = 1; q.push(z[o], o); again = true; } }
                }
            } else {
                for (int32_t c : cells) fill[c] = INT32_MAX;
                while (!q.empty()) {
                    const int32_t c = q.pop();
                    if (seen[c] == 2) continue;
                    seen[c] = 2; order[n++] = c;
                    for (int k = 0; k < 8; ++k) {
                        const int64_t o = (int64_t)c + nb[k]; if (o < 0 || o >= (int64_t)N || seen[o] == 2 || ty[o] > kHeld) continue;
                        if (ty[c] == kOut && std::abs((int)(o % w) - (int)(c % w)) > 1) continue;
                        const int back = k ^ (k < 4 ? 1 : 3); // the same link from o
                        const int32_t f = std::max(z[o], fill[c] + 1 + len[(size_t)o * 8 + back] * 8 / 1000);
                        if (f < fill[o]) { fill[o] = f; q.push(f, (int32_t)o); }
                    }
                }
            }
            double t1 = mine(); t[1] += t1 - t0; t0 = t1;
            // where each node drains, then the rain
            for (int32_t c : cells) {
                ar[c] = own[c]; r1[c] = r2[c] = -1; part[c] = 1024;
                const int32_t *W8 = &wt[(size_t)c * 8], *L8 = &len[(size_t)c * 8];
                if (s.split == 1) {
                    static const int facet[8][2] = { { 0, 4 }, { 0, 6 }, { 1, 5 }, { 1, 7 }, { 2, 4 }, { 2, 5 }, { 3, 6 }, { 3, 7 } };
                    int64_t top = 0, ratio = 0; int a = -1, b = -1;
                    for (const auto& f : facet) {
                        const int o1 = c + nb[f[0]], o2 = c + nb[f[1]]; if (ty[o1] == kNone || ty[o2] == kNone) continue;
                        const int64_t s1 = (int64_t)fill[c] - fill[o1], s2 = (int64_t)fill[o1] - fill[o2];
                        int64_t slope, rr;
                        if (s2 <= 0) { slope = s1; rr = 0; }
                        else if (s2 >= s1) { slope = ((int64_t)fill[c] - fill[o2]) * 1000 / 1414; rr = 65536; }
                        else { slope = (int64_t)Isqrt((uint64_t)(s1 * s1 + s2 * s2)); rr = s2 * 65536 / s1; }
                        if (slope > top) { top = slope; a = f[0]; b = f[1]; ratio = rr; }
                    }
                    if (a >= 0) {
                        const int64_t toDiag = (ratio + ratio * (65536 - ratio) / 65536 * 356 / 1024) >> 6; // the angle over 45 degrees, 1/1024
                        const bool one = fill[c + nb[a]] < fill[c], two = fill[c + nb[b]] < fill[c];
                        if (one && toDiag < 1024) { r1[c] = c + nb[a]; l1[c] = L8[a]; part[c] = (int32_t)(1024 - toDiag); if (two && toDiag > 0) { r2[c] = c + nb[b]; l2[c] = L8[b]; } else part[c] = 1024; }
                        else if (two) { r1[c] = c + nb[b]; l1[c] = L8[b]; }
                        if (r1[c] >= 0) continue;
                    }
                }
                int64_t best = 0; int pick = -1;
                for (int k = 0; k < 8; ++k) {
                    if (!L8[k]) continue;
                    const int64_t v = ((int64_t)fill[c] - fill[c + nb[k]]) * W8[k];
                    if (v > best) { best = v; r1[c] = c + nb[k]; l1[c] = L8[k]; pick = k; }
                }
                if (s.split == 2 && pick >= 0) {
                    static const int beside[8][2] = { { 4, 6 }, { 5, 7 }, { 4, 5 }, { 6, 7 }, { 0, 2 }, { 1, 2 }, { 0, 3 }, { 1, 3 } };
                    int64_t second = 0; int k2 = -1;
                    for (int k : beside[pick]) { if (!L8[k]) continue; const int64_t v = ((int64_t)fill[c] - fill[c + nb[k]]) * W8[k]; if (v > second) { second = v; k2 = k; } }
                    if (k2 >= 0) { r2[c] = c + nb[k2]; l2[c] = L8[k2]; part[c] = (int32_t)(1024 - second / ((best + second) / 1024 + 1)); }
                }
            }
            for (const auto& [c, a] : comes) ar[c] += a;
            for (size_t i = n; i-- > 0;) {
                const int32_t c = order[i]; if (ty[c] == kOut || r1[c] < 0) continue;
                if (mover && s.sides && ar[c] >= 1000000) { r2[c] = -1; part[c] = 1024; } // a river is one channel: split over two nodes, 1.4 km2 ran as two below 1 km2, neither of them drawn
                const int64_t a1 = r2[c] < 0 ? ar[c] : ar[c] * part[c] / 1024;
                ar[r1[c]] += a1; if (r2[c] >= 0) ar[r2[c]] += ar[c] - a1; // the rest, so no water is lost
            }
            for (int32_t c : seeds) ar[c] = 0;
            t1 = mine(); t[2] += t1 - t0; t0 = t1;
            if (step == s.steps) break;
            // the cut, downstream first
            refresh();
            if (s.rule >= 2 && !mover) { // give back what is missing, and what this step is likely to take: as much as the one before it
                int64_t sum = 0; for (int32_t c : cells) sum += z[c];
                back = std::max<int64_t>(0, start - sum + (step ? before + gave - sum : 0)); before = sum; gave = 0;
            }
            auto rise = [&](int32_t c) -> int64_t { return mover ? 0 : s.rule >= 2 ? weight > 0 ? back * up[c] / weight : 0 : (int64_t)up[c] * (step + 1) / s.steps - (int64_t)up[c] * step / s.steps; };
            for (size_t i = 0; i < n; ++i) {
                const int32_t c = order[i]; if (ty[c] != kLand || r1[c] < 0) continue;
                const int64_t more = MovingRiver::Eased(rise(c), (int64_t)tp[c] - z[c], s.cap ? std::max(1, s.ease) : 0), was = z[c] + more; gave += more;
                if (mover && s.bed && s.sides && fill[c] > z[c] + 1 && runs(c)) { // a river keeps its channel open under its water
                    const int32_t brim = std::max(1, fill[c] - deepAt(c, nullptr)), to = z[c] > brim ? brim : (int32_t)std::min<int64_t>({ brim, was + (fill[c] - z[c]) / 4, std::max(tp[c], z[c]) });
                    lo[c] = std::max(0, lo[c] + to - (int32_t)was); z[c] = to; continue;
                }
                if (fill[c] > z[c] + 1) { const int32_t to = (int32_t)std::min<int64_t>({ fill[c], was + (fill[c] - z[c]) / 4, std::max(tp[c], z[c]) }); lo[c] += std::max<int32_t>(0, (int32_t)(to - was)); z[c] = to; continue; } // under water: it silts up
                const int64_t F = (int64_t)s.cut * (int64_t)Isqrt((uint64_t)ar[c]) * (1300 - hard[c]) / 1000 * 65536 / s.steps; // times 1/length
                int64_t f1 = F / ((int64_t)kCell * l1[c]), f2 = 0, low1 = z[r1[c]], low2 = 0;
                if (low1 >= was) f1 = 0;
                if (r2[c] >= 0) { low2 = z[r2[c]]; f1 = f1 * part[c] / 1024; f2 = low2 >= was ? 0 : F / ((int64_t)kCell * l2[c]) * (1024 - part[c]) / 1024; }
                int64_t to = (was * 65536 + f1 * low1 + f2 * low2) / (65536 + f1 + f2);
                if (s.wall) to = std::min(to, std::max<int64_t>(low1, low1 + Stand(hard[c], lo[c]) * l1[c] / 1000));
                if (mover) to = mover->floorBeside((size_t)c, was, to); // the cut lowers a dry cell beside the river towards its lowest neighbour, wet or dry: same floor as the strip
                lo[c] = (int32_t)std::max<int64_t>(0, lo[c] + to - was); z[c] = (int32_t)to;
                if (s.corner && ar[c] >= s.corner) {
                    WearCorner(z.data(), z.data(), lo.data(), w, c, r1[c], z[c], [&](int32_t low, int32_t other) { return ty[other] != kNone && ty[low] == kLand; });
                }
            }
            t1 = mine(); t[3] += t1 - t0; t0 = t1;
            // slides and creep, from old values
            refresh();
            if (quick && mover) ground(); // the river moved
            if (quick) for (int y = 0; y < d; ++y) if (spanA[y] < spanB[y]) for (int k = 0; k < 2; ++k) { const size_t o = (size_t)y * w + spanA[y]; SweepReady(spanB[y] - spanA[y], s.bend, stand.data() + o, crp.data() + o, k, given.most[k].data() + o, given.all[k].data() + o, given.part[k].data() + o, given.creep.data() + o); }
            for (int k = 0; k < perStep; ++k) {
                if (quick) {
                    if (mover) { // the sweep writes z in place: floor the dry beside cells against the height before this sweep
                        std::vector<int32_t> before, beforeLo; before.reserve(floorCells.size()); beforeLo.reserve(floorCells.size());
                        for (int32_t c : floorCells) { before.push_back(z[c]); beforeLo.push_back(lo[c]); }
                        Sweep(SweepField{ w, d, s.bend, tag.data(), tp.data(), &given, soilStand, soil.data() }, z.data(), lo.data(), rows, span, wetSide);
                        for (size_t q = 0; q < floorCells.size(); ++q) { const int64_t floored = mover->floorBeside(floorCells[q], before[q], z[floorCells[q]]); if (floored > z[floorCells[q]]) { z[floorCells[q]] = (int32_t)floored; lo[floorCells[q]] = std::max<int32_t>(0, beforeLo[q] + (int32_t)(floored - before[q])); } }
                    } else Sweep(SweepField{ w, d, s.bend, tag.data(), tp.data(), &given, soilStand, soil.data() }, z.data(), lo.data(), rows, span, wetSide);
                    continue;
                }
                std::fill(outs.begin(), outs.end(), 0);
                for (int32_t c : cells) if (ty[c] != kOut) {
                    int64_t fall[8]; for (int q2 = 0; q2 < 8; ++q2) fall[q2] = ty[c + nb[q2]] == kNone ? 0 : (int64_t)z[c] - z[c + nb[q2]];
                    auto by = [&](int64_t f, int q2, int64_t most, int64_t creep) { return ty[c + nb[q2]] == kOut ? shed(f, most, creep, q2, s.bend, rm[c]) : give(f, most, creep, q2, s.bend); };
                    Shares(fall, lo[c], [&](int64_t f, int q2) { return by(f, q2, soilStand, (int64_t)soil[c]); }, [&](int64_t f, int q2) { return by(f, q2, stand[c], crp[c]); }, &outs[(size_t)c * 8]);
                }
                for (int32_t c : free_) {
                    int64_t v = 0; for (int q2 = 0; q2 < 8; ++q2) v += (int64_t)outs[(size_t)(c + nb[q2]) * 8 + kBack[q2]] - outs[(size_t)c * 8 + q2];
                    int64_t nz = std::min<int64_t>(z[c] + v, tp[c]);
                    if (mover) nz = mover->floorBeside(c, z[c], nz);
                    z2[c] = (int32_t)nz;
                }
                for (int32_t c : free_) { lo[c] = std::max(0, lo[c] + z2[c] - z[c]); z[c] = z2[c]; }
            }
            if (mover) for (int32_t c : free_) { mover->h[c] = z[c]; mover->sed[c] = lo[c]; }
            t[4] += mine() - t0;
        }
        if (s.outlet) {
            auto dig = [&](int32_t c, int32_t to, bool heldOk = false) { if ((ty[c] == kLand || (heldOk && ty[c] == kHeld)) && z[c] > to) { lo[c] = std::max(0, lo[c] - (z[c] - to)); z[c] = to; if (mover) { mover->h[c] = to; mover->sed[c] = lo[c]; } } };
            for (size_t i = 0; i < n; ++i) { // downstream first, so a hollow finds the outlets below it cut
                const int32_t c = order[i]; if ((ty[c] != kLand && !(ty[c] == kHeld && runs(c))) || fill[c] <= z[c] + 100 || r1[c] < 0) continue;
                bool pit = true; for (int k = 0; k < 8 && pit; ++k) { const int o = c + nb[k]; pit = ty[o] == kNone || feed[o] || z[o] > z[c] || (z[o] == z[c] && o > c); }
                if (!pit) continue;
                const bool old = ty[c] == kHeld; // only a stream in an old bed may walk and dig there
                int32_t o = r1[c]; int far = 1; bool way = true;
                while (way && ty[o] != kOut && z[o] >= z[c]) { way = (ty[o] == kLand || (old && ty[o] == kHeld)) && r1[o] >= 0 && ++far <= s.outlet; o = r1[o]; }
                if (!way) continue;
                const int32_t from = std::max(z[c], z[o]), down = from - z[o]; int32_t a = c; // evenly down to the lower ground; where a river stands higher, to its level: backwater
                for (int k = 1; a != o; ++k) {
                    const int32_t b = r1[a]; const int step = b - a, dx = b % w - a % w;
                    if (b != o) { dig(b, from - (int32_t)((int64_t)down * k / far), old); if (s.clear && ty[b] == kLand) tp[b] = std::min(tp[b], z[b]); }
                    if (dx && step != dx) { // between two diagonal nodes the lower one beside goes down too, as in the cut
                        const int e = a + dx, f = a + step - dx, q = z[e] != z[f] ? (z[e] < z[f] ? e : f) : std::min(e, f);
                        if (ty[e] != kNone && ty[f] != kNone) dig(q, std::max(z[a], from - (int32_t)((int64_t)down * k / far)));
                    }
                    a = b;
                }
            }
            for (int32_t c : cells) if (s.stream && ty[c] == kLand && ar[c] >= s.stream) tp[c] = std::min(tp[c], z[c]);
        }
        if (s.bed && s.sides && mover) { // the side rivers' beds, from the flow and the levels of the last step
            std::vector<int32_t> lev(N, INT32_MAX), bed(z);
            for (const auto& [c, a] : comes) for (int k = 0; k < 8; ++k) if (feed[c + nb[k]]) lev[c] = std::min(lev[c], z[c + nb[k]]); // the water it comes from
            for (size_t i = n; i-- > 0;) {
                const int32_t c = order[i], o = r1[c]; if (!runs(c)) continue;
                int32_t bank = z[c] + deepAt(c, nullptr); for (int k = 0; k < 8; ++k) { const int e = c + nb[k]; if (ty[e] != kNone && ty[e] != kOut && !runs(e)) bank = std::min(bank, std::max(z[e], z[c])); }
                lev[c] = std::min({ lev[c], bank, fill[c] > z[c] + 1 ? fill[c] : INT32_MAX }); if (o >= 0 && runs(o)) lev[o] = std::min(lev[o], lev[c]);
            }
            for (size_t i = 0; i < n; ++i) { const int32_t c = order[i], o = r1[c]; if (runs(c) && o >= 0 && (ty[o] == kOut || runs(o))) lev[c] = std::max(lev[c], ty[o] == kOut ? z[o] : lev[o]); } // backwater
            for (size_t i = 0; i < n; ++i) {
                const int32_t c = order[i]; if (!runs(c)) continue;
                int64_t half = 0; const int64_t deep = deepAt(c, &half); const int far = (int)std::min<int64_t>(6, half / 100), x = c % w, y = c / w;
                for (int v = std::max(0, y - far); v <= std::min(d - 1, y + far); ++v) for (int q = std::max(0, x - far); q <= std::min(w - 1, x + far); ++q) {
                    const int64_t d2 = (int64_t)((v - y) * (v - y) + (q - x) * (q - x)) * 10000; const int32_t e = v * w + q; if (d2 >= half * half || ty[e] == kOut || ty[e] == kNone || z[e] <= 0) continue;
                    bed[e] = std::min(bed[e], std::max(1, (int32_t)(lev[c] - deep + deep * d2 / (half * half)))); // not to 0: that is the sea to all who read it
                }
            }
            for (int32_t c : cells) if (bed[c] < z[c]) { lo[c] = std::max(0, lo[c] - (z[c] - bed[c])); z[c] = bed[c]; tp[c] = std::min(tp[c], z[c]); mover->h[c] = z[c]; mover->sed[c] = lo[c]; }
        }
        if (mover && s.sides) { // for wearCorners(); where a drawn channel hands its water over at a corner only, that step too
            auto node = [&](int32_t c) { return (int32_t)((Y + c / w) * W + X + c % w); };
            auto step = [&](int32_t c, int32_t o) { if (c % w != o % w && c / w != o / w) steps.push_back({ node(c), node(o) }); };
            for (int32_t c : cells) if (runs(c) && r1[c] >= 0) step(c, r1[c]);
            for (const auto& [c, a] : comes) if (runs(c)) {
                bool straight = false; for (int k = 0; k < 4; ++k) straight |= feed[c + nb[k]];
                for (int k = 4; k < 8 && !straight; ++k) if (feed[c + nb[k]]) step(c + nb[k], c);
            }
        }
        uint64_t v = 1469598103934665603ull;
        for (int32_t c : cells) {
            const size_t g = (size_t)(Y + c / w) * W + X + c % w;
            h[g] = mover ? mover->h[c] : z[c]; sed[g] = lo[c]; top[g] = tp[c]; rim[g] = rm[c]; if (mover) left.push_back({ (int32_t)g, ty[c] == kOut ? kOut : type[g] == kHeld ? kHeld : kLand, z[c] }); area[g] = (int32_t)std::min<int64_t>(ar[c], INT32_MAX); // m2
            v = mix(mix(mix(v, z[c]), lo[c]), ar[c]);
        }
        u.hash = v;
        // Draws (0.2 to 10 ha): how many of their links are diagonal, how many lie in a straight run of 6 and more, and on
        // the diagonal ones how high the ground between the two nodes stands over the upper one (a bead where it does).
        for (int32_t c : cells) {
            if (ty[c] != kLand || r1[c] < 0 || ar[c] < 2000 || ar[c] > 100000 || ty[r1[c]] == kOut) continue;
            const int o = r1[c], step = o - c, dx = o % w - c % w, dy = o / w - c / w; ++u.draws[0];
            int run = 1; for (int32_t q = o; run < 6 && r1[q] >= 0 && r1[q] - q == step && ty[r1[q]] != kOut; q = r1[q]) ++run;
            u.draws[1] += run >= 6;
            if (!dx || !dy) continue;
            ++u.draws[2];
            const int64_t up = std::min(z[c + dx], z[c + dy * w]) - (int64_t)std::max(z[c], z[o]); // the lower side node
            if (up > 100) ++u.draws[3];
            u.draws[4] += std::max<int64_t>(0, up);
        }
    }
    // The corner rule. A step from c to r over a corner passes between two nodes; the lower of them is worn down to `to`, if it may be. was: the
    // ground read; z: the ground worn (the same in the cut). The node, or -1.
    template <class May> static int32_t WearCorner(const int32_t* was, int32_t* z, int32_t* lo, int w, int32_t c, int32_t r, int32_t to, May&& may) {
        const int step = r - c, dx = r % w - c % w; if (!dx || step == dx) return -1;
        const int32_t a = c + dx, b = c + step - dx, low = was[a] != was[b] ? (was[a] < was[b] ? a : b) : std::min(a, b);
        if (z[low] <= to || !may(low, low == a ? b : a)) return -1;
        lo[low] = std::max(0, lo[low] - (z[low] - to)); z[low] = to;
        return low;
    }
    bool underLake(int32_t g, int32_t z) const { // as the export draws a lake: on the 25 m nodes over 0.5 m deep and those beside them
        const Field &H = in.all->fields.at("rivers25.height"), &L = *in.L; const int64_t a = FloorDiv((i0 + g % W) * kCell + 12, 25), b = FloorDiv((j0 + g / W) * kCell + 12, 25);
        for (int v = -1; v <= 1; ++v) for (int u = -1; u <= 1; ++u) if (const int32_t deep = L.at(a + u, b + v); deep > 500 && H.at(a + u, b + v) + deep > z) return true;
        return false;
    }
    // The same after the last sweep, at the side rivers of the reaches' units and nowhere else: down to the upper of the step's two beds, all read
    // from the closed ground, so that order and tile change nothing. A corner that is a side river's own node, or under a 25 m lake, has its water
    // already. One with dry ground beside it that would lie over 0.1 m under the 0.3 m of water on the corner stays: the water would end upright there. So does
    // one beside a low bank of a higher node of a stream: the export carries the lower of two levels out, and the bank lost its water.
    void wearCorners() {
        const std::vector<int32_t> was(h); std::vector<int32_t> nodes; std::vector<uint8_t> ours(h.size(), 0); worn = {};
        std::vector<std::array<int32_t, 4>> wornSteps; // (e, c, r, to), for the RAYLIBGAME_CORNER_STEPS print
        auto dry = [&](size_t o) { return type[o] != kOut && area[o] < 1000000; };
        for (const Left& a : left) ours[a.g] = dry(a.g);
        for (const auto& [c, r] : steps) {
            const int32_t to = type[r] == kOut ? was[c] : std::max(was[c], was[r]);
            const int32_t e = WearCorner(was.data(), h.data(), sed.data(), W, c, r, to, [&](int32_t low, int32_t) {
                int why = 0; // 1 own/wet node, 2 lake, 3 dry ground beside, 4 low bank of a higher node, 5 other water
                if (!ours[low]) { ++worn.stayOwn; ++worn.stay; return false; }
                bool may = !underLake(low, was[low]); if (!may) why = 2; const int x = low % W, y = low / W;
                for (int k = 0; k < 4 && may; ++k) {
                    const int u = x + kDx[k], v = y + kDy[k]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                    const size_t o = (size_t)v * W + u; if (!dry(o) || was[o] <= 0) continue;
                    may = was[o] >= to + 200; if (!may) { why = 3; break; }
                    for (int q = 0; q < 4 && may; ++q) { const int a = u + kDx[q], b = v + kDy[q]; if (a < 0 || b < 0 || a >= W || b >= D) continue; const size_t n = (size_t)b * W + a; may = type[n] == kOut || dry(n) || was[n] <= to || was[o] >= was[n] + 200; }
                    if (!may) why = 4;
                }
                // (board 15028) other water: a wet side neighbour other than c and r, over 1 m from `to` either way, stays shut.
                if (may) for (int k = 0; k < 4; ++k) {
                    const int u = x + kDx[k], v = y + kDy[k]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                    const size_t o = (size_t)v * W + u; if (o == (size_t)c || o == (size_t)r || dry(o)) continue;
                    if (std::abs(was[o] - to) > 1000) { may = false; why = 5; break; }
                }
                if (!may) { ++worn.stay; if (why == 1) ++worn.stayOwn; else if (why == 2) ++worn.stayLake; else if (why == 3) ++worn.stayDry; else if (why == 4) ++worn.stayBank; else if (why == 5) ++worn.otherWater; }
                return may;
            });
            if (e >= 0) { nodes.push_back(e); wornSteps.push_back({ e, c, r, to }); worn.stepAt.push_back({ e, c, r }); }
        }
        if (const char* show = getenv("RAYLIBGAME_CORNER_STEPS"); show && show[0])
            for (const auto& [e, c, r, to] : wornSteps) {
                printf("corner-worn: e %lld %lld, step %lld %lld -> %lld %lld, was c %lld r %lld e %lld, to %lld\n",
                       (long long)(i0 + e % W) * kCell, (long long)(j0 + e / W) * kCell,
                       (long long)(i0 + c % W) * kCell, (long long)(j0 + c / W) * kCell,
                       (long long)(i0 + r % W) * kCell, (long long)(j0 + r / W) * kCell,
                       (long long)was[c], (long long)was[r], (long long)was[e], (long long)to);
                for (int k = 0; k < 4; ++k) { const int x = e % W + kDx[k], y = e / W + kDy[k]; if (x < 0 || y < 0 || x >= W || y >= D) continue; const size_t o = (size_t)y * W + x;
                    printf("  neighbour %lld %lld: was %lld, type %d, area %lld, dry %d, c %d r %d\n",
                           (long long)(i0 + x) * kCell, (long long)(j0 + y) * kCell, (long long)was[o], (int)type[o], (long long)area[o], (int)dry(o), (int)(o == (size_t)c), (int)(o == (size_t)r)); }
            }
        std::sort(nodes.begin(), nodes.end()); nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end()); worn.nodes = nodes.size(); worn.at = nodes;
        for (int32_t e : nodes) {
            worn.most = std::max(worn.most, was[e] - h[e]);
            for (int k = 0; k < 8; ++k) {
                const int x = e % W + kDx[k], y = e / W + kDy[k]; if (x < 0 || y < 0 || x >= W || y >= D) continue;
                const size_t o = (size_t)y * W + x; const int64_t far = k < 4 ? 10000 : 14142, up = ((int64_t)h[o] - h[e]) * 1000 / far;
                worn.was = std::max(worn.was, ((int64_t)was[o] - was[e]) * 1000 / far); if (up > worn.steep) { worn.steep = up; worn.x = (i0 + e % W) * kCell; worn.y = (j0 + e / W) * kCell; }
            }
        }
    }
    static int64_t shed(int64_t f, int64_t most, int64_t creep, int k, int bend, int32_t rim) { // into the water, whose edge is `rim` away
        return rim ? give(f, most * rim / 1000, QuickDiv(creep * 1000, rim), 0, bend) : give(f, most, creep, k, bend);
    }
    static int64_t give(int64_t f, int64_t most, int64_t creep, int k, int bend = 0) { // from a node to one f lower
        if (k >= 4) most = most * 1448 >> 10;
        int64_t slow = f * creep;
        if (bend && creep) { const int64_t sc = most * bend / 100, all = sc * sc, rest = all - f * f; slow = f >= sc || rest * 4 <= all ? slow * 4 : QuickDiv(slow * (all >> 8), rest >> 8); }
        slow = std::min(slow, f * (65536 / 12)); // over eight neighbours at most half of a fall a sweep, else it swings up (18 sweeps in place of 90 did)
        return (f > most ? (f - most) >> (k < 4 ? 3 : 4) : 0) + (slow >> (k < 4 ? 16 : 17));
    }

    // What a node gives to its eight neighbours in one sweep, `fall` lower than it (0 and less: gives nothing). As loose ground it moves
    // only through the loose depth it has, `deep`: where that asks for more than lies there, every neighbour gets its share of what lies
    // there, and the part of the fall that is left goes by the rock's own rule, from the rock's surface. (Over 0.5 m the whole node
    // counted as loose for all the sweeps, and walls of hard rock fell 20 m for 0.8 m of soil, board 14127.) Each share is cut off to
    // whole mm once, for the giver and the taker. loose, rock (fall, neighbour): the two rules.
    template <class Loose, class Rock>
    static void Shares(const int64_t (&fall)[8], int64_t deep, Loose&& loose, Rock&& rock, int32_t* out) {
        int64_t asks = 0, soil[8] = {};
        if (deep) for (int q = 0; q < 8; ++q) if (fall[q] > 0) asks += soil[q] = loose(fall[q], q);
        if (deep && asks <= deep) { for (int q = 0; q < 8; ++q) out[q] = (int32_t)soil[q]; return; }
        for (int q = 0; q < 8; ++q) {
            const int64_t bare = fall[q] <= deep ? 0 : rock(fall[q] - deep, q);
            out[q] = (int32_t)(deep ? soil[q] * deep / asks + bare * (asks - deep) / asks : bare);
        }
    }

    // What a node with water beside it gives to the water in one of fine10's sweeps, 0 and less: the shares of Shares, added up, for
    // SweepBody's `wet`. fall: how far the water lies below it, 0 and less on every link that is not to water. asks 0: the first pass,
    // by the node's top ground (loose where any lies there, else rock); over 0: the node is short, what it asks for as loose ground in all.
    static int32_t WetGives(const int64_t (&fall)[8], int64_t deep, int64_t asks, int64_t soilStand, int64_t soilCreep, int64_t stand, int64_t creep, int bend, int32_t rim) {
        int64_t v = 0;
        for (int k = 0; k < 8; ++k) {
            const int64_t f = fall[k]; if (f <= 0) continue;
            const int64_t loose = deep ? shed(f, soilStand, soilCreep, k, bend, rim) : 0; if (deep && !asks) { v -= loose; continue; }
            const int64_t bare = f <= deep ? 0 : shed(f - deep, stand, creep, k, bend, rim); v -= asks ? loose * deep / asks + bare * (asks - deep) / asks : bare;
        }
        return (int32_t)v;
    }

    // The closing sweeps' ground, w x d nodes. stand, creep: of the ROCK; the loose ground's are one number each.
    struct Closing {
        int w = 0, d = 0, bend = 0; bool cross = true; int32_t looseStand = 0, looseCreep = 0;
        std::vector<int32_t> z, lo, stand, creep, top, rim, flr; std::vector<uint8_t> type; // flr: the river's level for a dry cell beside a wet one, INT32_MAX elsewhere
        void size(int W, int D) { w = W; d = D; const size_t n = (size_t)W * D; for (auto* v : { &z, &lo, &stand, &creep, &rim }) v->assign(n, 0); top.assign(n, INT32_MAX); flr.assign(n, INT32_MAX); type.assign(n, kLand); }
        void gives(size_t c, int32_t* out) const { // Shares
            if (type[c] == kOut) { std::fill_n(out, 8, 0); return; }
            size_t o[8]; int64_t fall[8]; for (int q = 0; q < 8; ++q) { o[q] = c + (ptrdiff_t)kDy[q] * w + kDx[q]; fall[q] = (int64_t)z[c] - z[o[q]]; }
            auto by = [&](int64_t f, int q, int64_t most, int64_t creeps) { return type[o[q]] == kOut ? shed(f, most, creeps, q, bend, rim[c]) : give(f, most, creeps, q, bend); };
            Shares(fall, lo[c], [&](int64_t f, int q) { return by(f, q, looseStand, looseCreep); }, [&](int64_t f, int q) { return by(f, q, stand[c], creep[c]); }, out);
        }
        // A node's change hangs on what its neighbours give, and that on their neighbours: the ring that rests grows by two nodes a sweep.
        void run(int sweeps, int threads) {
            std::vector<int32_t> zn(z), ln(lo);
            const int band = 32, bands = (d + band - 1) / band; // rows a thread takes at a time
            for (int k = 1; k <= sweeps; ++k) {
                const int e = 2 * k; if (w <= 2 * e || d <= 2 * e) return;
                ParallelCells((size_t)bands, threads, [&](size_t n) {
                    const int y0 = std::max(e, (int)n * band), y1 = std::min(d - e, ((int)n + 1) * band); if (y0 >= y1) return;
                    std::vector<int32_t> rows((size_t)w * 8 * 3); auto row = [&](int y) { return rows.data() + (size_t)(y % 3) * w * 8; };
                    auto fill = [&](int y) { int32_t* to = row(y); for (int x = e - 1; x <= w - e; ++x) gives((size_t)y * w + x, to + (size_t)x * 8); };
                    fill(y0 - 1); fill(y0);
                    for (int y = y0; y < y1; ++y) {
                        fill(y + 1);
                        for (int x = e; x < w - e; ++x) {
                            const size_t c = (size_t)y * w + x; zn[c] = z[c]; ln[c] = lo[c]; if (type[c] == kOut || (type[c] == kHeld && !cross)) continue;
                            int64_t v = 0; const int32_t* mine = row(y) + (size_t)x * 8;
                            for (int q = 0; q < 8; ++q) v += row(y + kDy[q])[(size_t)(x + kDx[q]) * 8 + kBack[q]] - (int64_t)mine[q];
                            int64_t nz = std::min<int64_t>(z[c] + v, top[c]); if (flr[c] != INT32_MAX) nz = MovingRiver::wearFloor(z[c], flr[c], nz);
                            zn[c] = (int32_t)nz; ln[c] = std::max(0, lo[c] + zn[c] - z[c]);
                        }
                    }
                });
                // the two rings that moved in the last sweep rest from now on
                auto rest = [&](int x, int y) { const size_t c = (size_t)y * w + x; zn[c] = z[c]; ln[c] = lo[c]; };
                for (int g = e - 2; g < e; ++g) { for (int x = g; x < w - g; ++x) { rest(x, g); rest(x, d - 1 - g); } for (int y = g; y < d - g; ++y) { rest(g, y); rest(w - 1 - g, y); } }
                z.swap(zn); lo.swap(ln);
            }
        }
    };
    static constexpr int kBack[8] = { 1, 0, 3, 2, 7, 6, 5, 4 }; // the way back along each of kDx, kDy
    int closeRing() const { return 2 * s.closing + 1 + (s.river != 0); } // nodes round the finished ground that the closing sweeps read; wearCorners() reads two nodes round a corner

    // Cut-only pass over the box (x0, y0, fw, fh) of a Closing grid: dry layered nodes only (type != kOut, layered),
    // lowest first by pre-pass height then index, integer math only, stand[] untouched. A node is lowered to the lowest
    // of neighbour + stand[c] (diagonal links: stand[c] * 1448 >> 10, as give() counts them), using neighbours' current
    // heights; lower neighbours are already final, higher ones clamp against this one when their turn comes. The target
    // stays above the lowest neighbour, so no new pit. Nodes outside the box (the ring) are never changed, so the result
    // does not depend on how the area is split.
    static void CutOnly(std::vector<int32_t>& z, const std::vector<uint8_t>& type, const std::vector<int32_t>& stand,
                        const std::vector<uint8_t>& layered, int w, int d, int x0, int y0, int fw, int fh) {
        std::vector<size_t> order; order.reserve((size_t)fw * fh);
        for (int y = y0; y < y0 + fh; ++y) for (int x = x0; x < x0 + fw; ++x) {
            const size_t c = (size_t)y * w + x;
            if (type[c] != kOut && layered[c]) order.push_back(c);
        }
        std::vector<int32_t> orig(z);
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return orig[a] != orig[b] ? orig[a] < orig[b] : a < b; });
        for (size_t c : order) {
            int64_t to = z[c];
            for (int k = 0; k < 8; ++k) {
                const int ox = (int)(c % (size_t)w) + kDx[k], oy = (int)(c / (size_t)w) + kDy[k];
                if (ox < 0 || oy < 0 || ox >= w || oy >= d) continue;
                const size_t o = (size_t)oy * w + ox;
                const int64_t allowed = k < 4 ? stand[c] : (int64_t)stand[c] * 1448 >> 10;
                to = std::min(to, (int64_t)z[o] + allowed);
            }
            if (to < z[c]) z[c] = (int32_t)to;
        }
    }

    // Sweeps over all the ground to be finished, reading worked units only.
    void close() {
        const double t0 = now();
        const int ring = closeRing(), X = fx - ring, Y = fy - ring, w = fw + 2 * ring, d = fh + 2 * ring;
        const size_t N = (size_t)w * d; const int sweepsAll = std::max(1, s.sweeps);
        Closing m; m.size(w, d); m.bend = s.bend; m.cross = s.cross != 0; m.looseStand = (int32_t)Stand(0, INT32_MAX); m.looseCreep = (int32_t)creepOf(0, INT32_MAX, sweepsAll);
        std::vector<uint8_t> layered(N, 0); // dry layered nodes: Massive(col, z) < 0 at the closing heights
        ParallelCells(N, threads, [&](size_t c) {
            const size_t g = (size_t)(Y + (int)(c / w)) * W + X + c % w;
            m.type[c] = type[g]; m.z[c] = type[g] == kOut ? level[g] : h[g]; m.lo[c] = sed[g]; m.top[c] = top[g]; m.rim[c] = rim[g]; if (type[g] == kOut) return;
            auto at = [&](size_t o) { return (int64_t)(type[o] == kOut ? level[o] : h[o]); };
            const int64_t face = std::max(std::abs(at(g + 1) - at(g - 1)), std::abs(at(g + W) - at(g - W)));
            const Column col = in.column((i0 + X + (int64_t)(c % w)) * kCell, (j0 + Y + (int64_t)(c / w)) * kCell);
            const int32_t hard = hardAt(col, m.z[c], face); m.stand[c] = (int32_t)Stand(hard, 0); m.creep[c] = (int32_t)creepOf(hard, 0, sweepsAll);
            layered[c] = Massive(col, m.z[c]) < 0;
            if (s.river) { // the wear floor beside the moved river, from its last nearZ
                const int64_t gx = i0 + X + (int64_t)(c % w), gy = j0 + Y + (int64_t)(c / w);
                if (gx >= river.i0 && gx < river.i0 + river.W && gy >= river.j0 && gy < river.j0 + river.D) {
                    const size_t rc = (size_t)(gy - river.j0) * river.W + (size_t)(gx - river.i0);
                    if (!river.wet(rc) && river.beside(rc)) m.flr[c] = river.nearZ[rc];
                }
            }
        });
        m.run(s.closing, threads);
        if (s.softBeds) CutOnly(m.z, m.type, m.stand, layered, w, d, ring, ring, fw, fh);
        for (size_t c = 0; c < N; ++c) if (m.type[c] != kOut) { const size_t g = (size_t)(Y + (int)(c / w)) * W + X + c % w; h[g] = m.z[c]; sed[g] = m.lo[c]; }
        tClose = now() - t0;
    }

    // The units as worked, before the river's channel is put in and the closing sweeps: more units are worked against this.
    struct Worked { std::vector<int32_t> h, sed, level; std::vector<uint8_t> type; } raw;

    void run() {
        const double t0 = now();
        finish(0);
        wall = now() - t0;
    }
    void finish(size_t from) { // works the units from `from` on, then closes
        std::atomic<size_t> next{ from };
        std::vector<std::array<double, 5>> spent((size_t)threads, std::array<double, 5>{});
        auto go = [&](int id) { double t[5] = {}; for (size_t k; (k = next.fetch_add(1)) < units.size();) if (!pasted(units[k].label)) work(units[k], t); for (int q = 0; q < 5; ++q) spent[id][q] = t[q]; };
        std::vector<std::thread> team; for (int k = 1; k < threads; ++k) team.emplace_back(go, k);
        go(0); for (auto& t : team) t.join();
        for (const auto& t : spent) for (int q = 0; q < 5; ++q) cpu[q] += t[q];
        for (size_t k = from; k < units.size(); ++k) if (const WorkedReach* b = pasted(units[k].label)) paste(units[k], *b);
        raw = { h, sed, level, type };
        for (const Left& a : left) { type[a.g] = a.type; if (a.type == kOut) level[a.g] = a.level; }
        close();
        if (s.corners && !steps.empty()) wearCorners();
    }
    // `lakes`, once after run() (the layer has no use for it): the water that stands on the finished ground, flooded from the
    // outlets at their levels. A pond of the box may run out far outside it, so the flood is repeated with more finished ground
    // until all that decides the box's water is finished; else the ground outside the box, and so the box, changed the result. Water goes over unit borders here: held to its unit, seed 7 had a pond of 20 m that runs out
    // over the border. A node the run held as an outlet for a 25 m lake is none here: the finished ground decides where the
    // water runs out, and at the 25 m level such nodes stood up to 16.8 m deep over lower ground. It stays one only on the edge
    // of the window or of the world, beyond which no ground is known. Drawn water and the sea keep their own level, the moving
    // river's channel the river's; that channel is no lake.
    void pond() {
        const std::vector<int32_t> was(std::move(lakes)); std::vector<int32_t> from;
        const size_t units0 = units.size();
        for (;;) {
            flood(was, from);
            if (!grow(from)) break;
            h = raw.h; sed = raw.sed; level = raw.level; type = raw.type;
            const size_t n = units.size(); gather(); finish(n);
        }
        if (fw != bw || fh != bh) printf("%s: standing water: finished ground %d x %d nodes for a box of %d x %d, %zu more units\n", s.name.c_str(), fw, fh, bw, bh, units.size() - units0);
    }
    // Widens the finished ground to what decides the water of the box: each node's way out to its outlet, and each pond that
    // reaches into the box with the nodes round it (a lower way out would have to leave through them). False: it is all finished.
    bool grow(const std::vector<int32_t>& from) {
        std::vector<uint8_t> way(h.size(), 0), body(h.size(), 0); std::vector<int32_t> go;
        int x0 = fx, y0 = fy, x1 = fx + fw, y1 = fy + fh;
        auto need = [&](int x, int y) { x0 = std::min(x0, x); y0 = std::min(y0, y); x1 = std::max(x1, x + 1); y1 = std::max(y1, y + 1); };
        for (int y = by; y < by + bh; ++y) for (int x = bx; x < bx + bw; ++x) {
            const int32_t c = y * W + x;
            for (int32_t a = c; a >= 0 && !way[a]; a = from[a]) { way[a] = 1; need(a % W, a / W); }
            if (lakes[c] && !body[c]) { body[c] = 1; go.push_back(c); }
        }
        while (!go.empty()) {
            const int32_t c = go.back(); go.pop_back();
            for (int k = 0; k < 8; ++k) {
                const int u = c % W + kDx[k], v = c / W + kDy[k]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                const int32_t o = v * W + u; need(u, v);
                if (lakes[o] && !body[o]) { body[o] = 1; go.push_back(o); }
            }
        }
        const int edge = closeRing() + 2; // the closing pass and its ring stay in the window
        const int X0 = std::max(x0, std::min(edge, fx)), Y0 = std::max(y0, std::min(edge, fy)), X1 = std::min(x1, std::max(W - edge, fx + fw)), Y1 = std::min(y1, std::max(D - edge, fy + fh));
        const bool more = X0 < fx || Y0 < fy || X1 > fx + fw || Y1 > fy + fh;
        if (!more && (X0 > x0 || Y0 > y0 || X1 < x1 || Y1 < y1)) printf("%s: standing water of the box runs out over the margin: it depends on the area asked for\n", s.name.c_str());
        fx = X0; fy = Y0; fw = X1 - X0; fh = Y1 - Y0;
        return more;
    }
    // One flood of the ground as it is. `from`: the node each node's water leaves by, -1 at an outlet or where none reaches.
    void flood(const std::vector<int32_t>& was, std::vector<int32_t>& from) {
        const size_t N = h.size();
        std::vector<int32_t> fill(N, INT32_MIN); std::vector<uint8_t> seen(N, 0), channel(N, 0); RadixQueue q;
        lakes.assign(N, 0); from.assign(N, -1);
        for (const Left& a : left) if (a.type == kOut) channel[a.g] = 1;
        for (size_t c = 0; c < N; ++c) if (type[c] == kOut) {
            int32_t at = level[c];
            if (was[c] && !channel[c]) { // `was`: nodes of a 25 m lake, held at its level
                const int x = (int)(c % W), y = (int)(c / W); const int64_t i = i0 + x, j = j0 + y;
                const bool edge = !x || !y || x == W - 1 || y == D - 1 || i * kCell <= in.world.x0 || j * kCell <= in.world.y0 || i * kCell >= in.world.x1 || j * kCell >= in.world.y1;
                if (h[c] <= 0) at = 0;
                else if (in.Wa->at(i, j) < 0 && !(s.river && moved[c])) at = h[c] + in.De->at(i, j);
                else if (!edge) continue;
                lakes[c] = std::max(0, at - h[c]);
            }
            fill[c] = at; seen[c] = 1; q.push(at, (int32_t)c);
        }
        while (!q.empty()) {
            const int32_t c = q.pop(); const int x = c % W, y = c / W;
            for (int k = 0; k < 8; ++k) {
                const int u = x + kDx[k], v = y + kDy[k]; if (u < 0 || v < 0 || u >= W || v >= D) continue;
                const size_t o = (size_t)v * W + u; if (seen[o]) continue;
                seen[o] = 1; from[o] = c; fill[o] = std::max(h[o], fill[c]); lakes[o] = fill[o] - h[o]; q.push(fill[o], (int32_t)o);
            }
        }
    }
    uint64_t hashBox(int x0, int y0, int w, int d, const std::vector<int32_t>* of = nullptr) const { uint64_t v = 1469598103934665603ull; const std::vector<int32_t>& a = of ? *of : h; for (int y = y0; y < y0 + d; ++y) for (int x = x0; x < x0 + w; ++x) v = mix(v, a[(size_t)y * W + x]); return v; }

    // mm to the water's edge: the river where it is now, the drawn channels elsewhere; side rivers of 1 km2 and more in the reach's unit
    std::vector<int32_t> water() const {
        std::vector<int32_t> wa((size_t)W * D); for (size_t c = 0; c < wa.size(); ++c) wa[c] = in.Wa->at(i0 + (int64_t)(c % W), j0 + (int64_t)(c / W));
        if (!s.river) return wa;
        for (size_t c = 0; c < wa.size(); ++c) if (moved[c]) wa[c] = 5000000; // the reach left it
        if (s.river == 2) for (const Left& a : left) wa[a.g] = nearD_[a.g] == INT32_MAX ? 5000000 : (nearD_[a.g] - half_[a.g]) * 100;
        else for (const Left& a : left) {
            const int64_t c = (j0 + a.g / W - river.j0) * river.W + i0 + a.g % W - river.i0;
            wa[a.g] = river.nearD[c] == INT32_MAX ? 5000000 : (river.nearD[c] - river.nearHalf[c]) * 100;
        }
        for (const Left& a : left) if (area[a.g] >= 1000000 && a.type != kOut) {
            const int x = a.g % W, y = a.g / W;
            int64_t asks = RiverShape::OldHalf(area[a.g] / 1000);
            if (RiverWidth()) { // by the fall over the next 25 nodes down the stream: the largest flow beside each
                int32_t c2 = a.g; int64_t len = 0;
                for (int k = 0; k < 25; ++k) {
                    int32_t to = -1; bool slant = false; const int X = c2 % W, Y = c2 / W;
                    for (int v = std::max(0, Y - 1); v <= std::min(D - 1, Y + 1); ++v) for (int q = std::max(0, X - 1); q <= std::min(W - 1, X + 1); ++q) { const int32_t o = v * W + q; if (h[o] <= h[c2] && area[o] > area[to < 0 ? c2 : to]) { to = o; slant = v != Y && q != X; } }
                    if (to < 0) break;
                    len += slant ? 14 : 10; c2 = to;
                }
                asks = RiverShape::Asks(area[a.g] / 1000, len ? (int64_t)(h[a.g] - h[c2]) * 1000 / len : 6000);
            }
            const int half = (int)RiverShape::Half(asks) * 100; // mm
            for (int v = std::max(0, y - 6); v <= std::min(D - 1, y + 6); ++v) for (int q = std::max(0, x - 6); q <= std::min(W - 1, x + 6); ++q) {
                int32_t& to = wa[(size_t)v * W + q]; to = std::min(to, (int32_t)Root40((int64_t)((v - y) * (v - y) + (q - x) * (q - x)) * 100000000) - half);
            }
        }
        return wa;
    }

    void save(const std::string& dir) const {
        auto field = [&](const char* what, auto&& at) {
            FILE* f = fopen((dir + "/" + s.name + "." + what + ".fld").c_str(), "wb"); if (!f) return;
            struct { char id[8]; uint64_t key, hash; int64_t i, j; int32_t w, h, cell, pad; } head = { { 'F', 'I', 'N', 'E', '1', 0, 0, 0 }, 0, 0, i0 + bx, j0 + by, bw, bh, kCell, 0 };
            static_assert(sizeof head == 56);
            std::vector<int32_t> v((size_t)bw * bh);
            for (int y = 0; y < bh; ++y) for (int x = 0; x < bw; ++x) v[(size_t)y * bw + x] = at((size_t)(by + y) * W + bx + x);
            fwrite(&head, sizeof head, 1, f); fwrite(v.data(), 4, v.size(), f); fclose(f);
        };
        field("height", [&](size_t c) { return h[c]; }); field("start", [&](size_t c) { return first[c]; }); field("sed", [&](size_t c) { return sed[c]; });
        field("area", [&](size_t c) { return area[c]; }); field("type", [&](size_t c) { return (int32_t)type[c]; }); field("unit", [&](size_t c) { return label[c]; });
        field("lake", [&](size_t c) { return lakes[c]; });
        const std::vector<int32_t> wa = water();
        if (s.river == 2) {
            for (int32_t q : in.book->touch(i0 + bx, j0 + by, i0 + bx + bw - 1, j0 + by + bh - 1)) in.book->done.at(q).river.saveLine(dir, s.name + "." + std::to_string(q));
            field("was", [&](size_t c) { return was_[c]; }); field("shut", [&](size_t c) { return shut_[c]; }); field("near", [&](size_t c) { return nearD_[c]; });
        }
        if (s.river == 1) {
            river.saveLine(dir, s.name);
            std::vector<int32_t> old(wa.size(), 0); for (const Left& a : left) old[a.g] = river.was[(j0 + a.g / W - river.j0) * river.W + i0 + a.g % W - river.i0];
            field("was", [&](size_t c) { return old[c]; });
            std::vector<int32_t> sh(wa.size(), 0); for (const Left& a : left) sh[a.g] = river.shut[(j0 + a.g / W - river.j0) * river.W + i0 + a.g % W - river.i0];
            field("shut", [&](size_t c) { return sh[c]; });
            std::vector<int32_t> nd(wa.size(), INT32_MAX); for (const Left& a : left) nd[a.g] = river.nearD[(j0 + a.g / W - river.j0) * river.W + i0 + a.g % W - river.i0];
            field("near", [&](size_t c) { return nd[c]; });
            field("hard", [&](size_t c) { return RockHard(in.column((i0 + (int64_t)(c % W)) * kCell, (j0 + (int64_t)(c / W)) * kCell), h[c], kCell); });
        }
        field("water", [&](size_t c) { return wa[c]; });
    }

    // Do beds show: the mean slope on hard beds and on soft ones, layered rock on valley sides only (the start ground over
    // 10 degrees across 100 m). `z` gives the ground at a node, mm.
    template <class G> void beds(const char* what, G&& z) const {
        double sum[3] = {}; size_t n[3] = {};
        for (int y = by + 6; y < by + bh - 6; ++y) for (int x = bx + 6; x < bx + bw - 6; ++x) {
            const size_t c = (size_t)y * W + x; if (type[c] == kOut) continue;
            const int64_t gx = first[c + 5] - first[c - 5], gy = first[c + (size_t)5 * W] - first[c - (size_t)5 * W];
            if (gx * gx + gy * gy < (int64_t)17600 * 17600) continue;
            const Column k = in.column((i0 + x) * kCell, (j0 + y) * kCell); if (Massive(k, z(x, y)) >= 0) continue;
            const int32_t hard = RockHard(k, z(x, y), 20); const int g = hard <= 250 ? 0 : hard >= 500 ? 2 : 1;
            const double a = z(x + 1, y) - z(x - 1, y), b = z(x, y + 1) - z(x, y - 1); sum[g] += __builtin_sqrt(a * a + b * b) / 20000; ++n[g];
        }
        printf("%s: beds, %s: mean slope on soft beds %.3f (%zu nodes), between %.3f (%zu), on hard beds %.3f (%zu); hard / soft %.2f\n", s.name.c_str(), what, sum[0] / std::max<size_t>(1, n[0]), n[0], sum[1] / std::max<size_t>(1, n[1]), n[1], sum[2] / std::max<size_t>(1, n[2]), n[2], (sum[2] / std::max<size_t>(1, n[2])) / std::max(1e-9, sum[0] / std::max<size_t>(1, n[0])));
    }
    // A row every 5 m along the line: distance, start, end, the drawn ground if there (mm), then the hardness from `low` up, a value a metre.
    void section(const Result& r, const std::string& dir) const {
        const int64_t ax = s.line[0], ay = s.line[1], vx = s.line[2] - ax, vy = s.line[3] - ay, len = (int64_t)Isqrt((uint64_t)(vx * vx + vy * vy)); if (!len) return;
        FILE* f = fopen((dir + "/" + s.name + ".section.txt").c_str(), "w"); if (!f) return;
        Field now; now.cell = kCell; now.i0 = i0; now.j0 = j0; now.w = W; now.h = D; now.v = h;
        const Field *a = &r.fields.at("course10.height"), *drawn = r.fields.count("weather5.height") ? &r.fields.at("weather5.height") : r.fields.count("creek5.height") ? &r.fields.at("creek5.height") : a;
        int32_t lo = INT32_MAX, hi = INT32_MIN;
        for (int64_t d = 0; d <= len; d += 5) { const int32_t z = a->sample(ax + vx * d / len, ay + vy * d / len); lo = std::min(lo, z); hi = std::max(hi, z); }
        lo = (int32_t)FloorDiv(lo, 1000) - 20; hi = (int32_t)FloorDiv(hi, 1000) + 20;
        fprintf(f, "%d %d\n", lo, hi);
        for (int64_t d = 0; d <= len; d += 5) {
            const int64_t x = ax + vx * d / len, y = ay + vy * d / len; const Column k = in.column(x, y);
            fprintf(f, "%lld %d %d %d", (long long)d, a->sample(x, y), now.sample(x, y), drawn->sample(x, y));
            for (int32_t z = lo; z < hi; ++z) fprintf(f, " %d", RockHard(k, z * 1000 + 500, 10));
            fprintf(f, "\n");
        }
        fclose(f);
    }

    // The mean height of the land in the box, its highest place, and the relief in squares of 500 m (mean and largest).
    template <class G> void heights(const char* what, G&& z) const {
        int64_t sum = 0, n = 0, rel = 0, squares = 0; int32_t top = INT32_MIN, most = 0;
        for (int b = 0; b + 50 < bh; b += 50) for (int a = 0; a + 50 < bw; a += 50) {
            int32_t lo = INT32_MAX, hi = INT32_MIN;
            for (int y = by + b; y < by + b + 50; ++y) for (int x = bx + a; x < bx + a + 50; ++x) {
                if (type[(size_t)y * W + x] == kOut) continue;
                const int32_t v = z(x, y); sum += v; ++n; lo = std::min(lo, v); hi = std::max(hi, v);
            }
            if (hi < lo) continue;
            rel += hi - lo; ++squares; top = std::max(top, hi); most = std::max(most, hi - lo);
        }
        printf("%s: heights, %s: mean %.2f m, highest %.2f m, relief over 500 m mean %.1f m, largest %.1f m\n", s.name.c_str(), what, sum / 1000.0 / std::max<int64_t>(1, n), top / 1000.0, rel / 1000.0 / std::max<int64_t>(1, squares), most / 1000.0);
    }

    // The rim question: how far a crest stands over the ground 30 to 50 m round it (mm), on held borders and on the free
    // ridges inside the units, found by the same rule on the same ground. A crest: higher than both sides 40 m off in one of
    // four directions, by 0.5 m at least.
    void rims(const std::vector<int32_t>& z, const char* what) const {
        // the fall between two straight neighbours, across a unit border and between two nodes of a crest's own unit beside it
        int64_t step[2] = {}, count[2] = {};
        for (int y = by; y < by + bh; ++y) for (int x = bx; x < bx + bw; ++x) for (int q : { 0, 2 }) {
            const size_t c = (size_t)y * W + x, o = c + (q ? W : 1), back = c - (q ? W : 1);
            if (type[c] == kOut || type[o] == kOut || type[back] == kOut || label[c] == label[o]) continue;
            step[1] += std::abs(z[c] - z[o]); ++count[1];
            if (label[back] == label[c]) { step[0] += std::abs(z[c] - z[back]); ++count[0]; }
        }
        printf("%s: %s: mean fall over 10 m across a unit border %.2f m, beside it %.2f m\n", s.name.c_str(), what, step[1] / 1000.0 / std::max<int64_t>(1, count[1]), step[0] / 1000.0 / std::max<int64_t>(1, count[0]));
        struct { std::vector<int32_t> over, bend; } g[2];
        static const int ringX[16] = { 3, 4, 5, 4, 3, 3, 0, 0, -3, -4, -5, -4, -3, -3, 0, 0 }, ringY[16] = { 0, 0, 0, 3, 3, -3, 4, 5, 0, 0, 0, -3, -3, 3, -4, -5 };
        for (int y = by + 6; y < by + bh - 6; ++y) for (int x = bx + 6; x < bx + bw - 6; ++x) {
            const size_t c = (size_t)y * W + x; if (type[c] == kOut) continue;
            bool crest = false, clear = true;
            for (int q = 0; q < 8 && clear; ++q) clear = type[c + (ptrdiff_t)kDy[q] * W * 4 + kDx[q] * 4] != kOut;
            if (!clear) continue;
            for (int q : { 0, 2, 4, 5 }) { const ptrdiff_t o = ((ptrdiff_t)kDy[q] * W + kDx[q]) * (q < 4 ? 4 : 3); crest |= z[c] - std::max(z[c + o], z[c - o]) > 500; }
            if (!crest) continue;
            const bool held = type[c] == kHeld;
            if (!held) { bool near = false; for (int b = -6; b <= 6 && !near; ++b) for (int a = -6; a <= 6; ++a) if (type[c + (ptrdiff_t)b * W + a] == kHeld) { near = true; break; } if (near) continue; }
            int64_t sum = 0, lap = 0;
            for (int q = 0; q < 16; ++q) sum += z[c + (ptrdiff_t)ringY[q] * W + ringX[q]];
            for (int q = 0; q < 8; ++q) lap += z[c + (ptrdiff_t)kDy[q] * W + kDx[q]];
            g[held].over.push_back((int32_t)(z[c] - sum / 16)); g[held].bend.push_back((int32_t)(z[c] - lap / 8));
        }
        for (int k : { 1, 0 }) {
            auto& v = g[k].over; if (v.empty()) continue;
            int64_t sum = 0, bend = 0; for (int32_t a : v) sum += a; for (int32_t a : g[k].bend) bend += a;
            std::sort(v.begin(), v.end());
            printf("%s: %s, %s: %zu nodes, over the ground 30-50 m round it mean %.2f m, median %.2f, p90 %.2f; over its 8 neighbours mean %.3f m\n", s.name.c_str(), what, k ? "held borders" : "free ridges", v.size(), sum / 1000.0 / v.size(), v[v.size() / 2] / 1000.0, v[v.size() * 9 / 10] / 1000.0, bend / 1000.0 / v.size());
        }
    }
};

inline ReachBook::ReachBook(const Result& r, const Config& c, const FineSettings& set, const MovingSettings& m, const std::vector<Layer>* l) : cfg(c), s(set), mv(m), given(&r), from(&r) {
    if (l) { list = *l; while (!list.empty() && list.back().name != "course10") list.pop_back(); }
    const Field &A = r.fields.at("rivers25.area"), &dn = r.fields.at("rivers25.down"), &H = r.fields.at("rivers25.height");
    lakes = Lakes::Of(dn, r.fields.at("rivers25.lake"), H); all = Reaches(A, dn, H, lakes); piece = RiverPieces(A, dn, &lakes);
    owner.assign(piece.size(), -1); on.assign(piece.size(), -1); part.assign(piece.size(), 0); label.assign(all.size(), -1); ground.resize(all.size()); way.resize(all.size());
    std::vector<uint8_t> p, o; const int e = FineErosion::kRound;
    for (int32_t q = 0; q < (int32_t)all.size(); ++q) if (all[q].moves()) {
        ReachParts(all[q].nodes, piece, A, dn, lakes, p, o); Rect g, v;
        for (size_t k = 0; k < piece.size(); ++k) if (p[piece[k]]) {
            if (label[q] < 0) label[q] = piece[k];
            if (owner[piece[k]] >= 0 && owner[piece[k]] != q) good = false; // Stack.ReachesShareNoGround
            owner[piece[k]] = q; part[piece[k]] = p[piece[k]]; if (o[k]) on[k] = q;
            const int64_t i = FloorDiv((A.i0 + (int64_t)(k % A.w)) * 25, 10), j = FloorDiv((A.j0 + (int64_t)(k / A.w)) * 25, 10); g.add(i, j); if (o[k]) v.add(i, j);
        }
        for (Rect* a : { &g, &v }) { a->x0 -= e; a->y0 -= e; a->x1 += e; a->y1 += e; }
        ground[q] = g; way[q] = v;
    }
    if (!good) printf("reaches: two of them claim the same ground\n");
}
inline bool ReachBook::covers(const Result& r, const Rect& a) const {
    for (const char* n : { "course10.height", "slopes10.height" }) {
        const Field& f = r.fields.at(n); const Box& w = cfg.world;
        if (std::max(a.x0, FloorDiv(w.x0, 10)) < f.i0 || std::max(a.y0, FloorDiv(w.y0, 10)) < f.j0 || std::min(a.x1, FloorDiv(w.x1, 10)) > f.i0 + f.w - 1 || std::min(a.y1, FloorDiv(w.y1, 10)) > f.j0 + f.h - 1) return false;
    }
    return true;
}
inline bool ReachBook::need(int64_t x0, int64_t y0, int64_t x1, int64_t y1) {
    std::vector<int32_t> todo; for (int32_t q : touch(x0, y0, x1, y1)) if (!done.count(q)) todo.push_back(q);
    if (!good || todo.empty()) return good;
    Rect a; std::map<int32_t, int> draw;
    for (int32_t q : todo) { Rect w = ground[q]; w.x0 -= kEdge; w.y0 -= kEdge; w.x1 += kEdge; w.y1 += kEdge; a.add(w); for (int32_t o : touch(w.x0, w.y0, w.x1, w.y1)) { draw[o] = 1; a.add(way[o]); } }
    if (covers(*given, a)) from = given;
    else if (!covers(own.fields.count("course10.height") ? own : *given, a)) {
        const Box& w = cfg.world; Config c = cfg; c.dir.clear(); c.only.clear();
        c.area = { std::max(w.x0, a.x0 * 10), std::max(w.y0, a.y0 * 10), std::min(w.x1, a.x1 * 10), std::min(w.y1, a.y1 * 10) };
        if (list.empty()) { printf("reaches: their ground, %lld %lld to %lld %lld m, reaches over the ground built\n", (long long)c.area.x0, (long long)c.area.y0, (long long)c.area.x1, (long long)c.area.y1); return false; }
        own = stack::Run(list, c); if (!own.ok) { printf("reaches: %s\n", own.error.c_str()); return false; }
        printf("reaches: the stack run for them, %lld %lld to %lld %lld m\n", (long long)c.area.x0, (long long)c.area.y0, (long long)c.area.x1, (long long)c.area.y1);
        from = &own;
    } else from = &own;
    lines.clear();
    for (const auto& [q, n] : draw) { MovingRiver v; v.s = mv; v.seed = cfg.seed; v.threads = 1; if (!v.on(*from, all[q], lakes)) return false; lines[q] = std::move(v); }
    FineInputs in = FineInputs::Of(*from, cfg); in.move = &mv; in.book = this;
    std::sort(todo.begin(), todo.end(), [&](int32_t p, int32_t q) { auto size = [&](int32_t k) { return (ground[k].x1 - ground[k].x0) * (ground[k].y1 - ground[k].y0); }; return size(p) != size(q) ? size(p) > size(q) : p < q; }); // only for the threads' sake
    std::vector<WorkedReach> out(todo.size()); std::vector<uint8_t> bad(todo.size(), 0); std::atomic<size_t> next{ 0 };
    auto go = [&] { for (size_t k; (k = next.fetch_add(1)) < todo.size();) {
        const double t0 = FineErosion::now(); const int32_t q = todo[k]; const Rect& g = ground[q];
        FineErosion m; m.s = s; m.only = q; m.edge = kEdge;
        if (!m.load(in, g.x0, g.y0, (int)(g.x1 - g.x0) + 1, (int)(g.y1 - g.y0) + 1, cfg.seed, 1) || m.units.size() != 1) { bad[k] = 1; continue; }
        double t[5] = {}; FineErosion::Unit& u = m.units[0]; m.work(u, t);
        WorkedReach& w = out[k]; w.label = u.label; w.i0 = m.i0 + u.x0 - 1; w.j0 = m.j0 + u.y0 - 1; w.W = u.x1 - u.x0 + 3; w.D = u.y1 - u.y0 + 3; /* as work() has it: its channel may lie on the ring */ w.nodes = m.left.size(); w.comes = m.inflow.size(); w.hash = u.hash; w.cutOff = u.cutOff; w.start = lines.at(q);
        const size_t N = (size_t)w.W * w.D; w.in.assign(N, 0); w.type.assign(N, 0); for (auto* v : { &w.h, &w.sed, &w.top, &w.rim, &w.area, &w.level, &w.was, &w.shut, &w.nearD, &w.half }) v->assign(N, 0);
        const MovingRiver& r = m.river;
        for (const FineErosion::Left& l : m.left) {
            const int x = l.g % m.W, y = l.g / m.W; const size_t o = (size_t)(y - u.y0 + 1) * w.W + (x - u.x0 + 1), c = (size_t)((m.j0 + y - r.j0) * r.W + m.i0 + x - r.i0);
            w.in[o] = 1; w.type[o] = l.type; w.level[o] = l.level; w.h[o] = m.h[l.g]; w.sed[o] = m.sed[l.g]; w.top[o] = m.top[l.g]; w.rim[o] = m.rim[l.g]; w.area[o] = m.area[l.g];
            w.was[o] = r.was[c]; w.shut[o] = r.shut[c]; w.nearD[o] = r.nearD[c]; w.half[o] = r.nearHalf[c];
        }
        auto there = [&](int32_t g) { return (int32_t)((g / m.W - u.y0 + 1) * w.W + g % m.W - u.x0 + 1); };
        for (const auto& [c, o] : m.steps) w.steps.push_back({ there(c), there(o) });
        for (const MovingRiver::Point& a : r.line) w.river.rock.push_back(r.column((size_t)std::max<int64_t>(0, r.cellAt(a.x, a.y))));
        w.river.s = r.s; w.river.line = r.line; w.river.loops = r.loops; w.river.width = r.width; w.river.deep = r.deep; w.wall = FineErosion::now() - t0;
    } };
    std::vector<std::thread> team; for (int k = 1; k < std::min(cfg.threads, (int)todo.size()); ++k) team.emplace_back(go);
    go(); for (auto& t : team) t.join();
    bool fine = true;
    for (size_t k = 0; k < todo.size(); ++k) {
        const Reach& a = all[todo[k]]; const WorkedReach& w = out[k]; if (bad[k]) { printf("reach %d: could not be worked\n", todo[k]); return false; }
        int rises = 0; for (size_t n = 0; n + 1 < w.river.line.size(); ++n) rises += w.river.line[n + 1].z > w.river.line[n].z;
        printf("reach %d: %s to %s%s, %.0f km2 at its end, %zu nodes long; its unit %.2f km2%s; levels %.1f to %.1f m, %d rises, %zu cut-offs, %zu rivers come in; %.1f s on one thread; hash %016llx\n", todo[k], a.head, a.tail, a.cut ? " (up to its ground)" : "", a.area / 1000.0, a.nodes.size(), w.nodes / 10000.0,
               w.cutOff ? " (NOT WHOLE)" : "", w.river.line[0].z / 1000.0, w.river.line.back().z / 1000.0, rises, w.river.loops.size(), w.comes, w.wall, (unsigned long long)w.hash);
        fine &= !rises && !w.cutOff; done[todo[k]] = std::move(out[k]);
    }
    return fine;
}

// list: the stack `r` came from, run again where a reach leaves r's ground (river 2)
inline bool RunFine(const Result& r, const Config& cfg, const FineSettings& s, const MovingSettings& mv = {}, const std::vector<Layer>* list = nullptr) {
    auto load1 = [] { double v = 0; if (FILE* f = fopen("/proc/loadavg", "r")) { if (fscanf(f, "%lf", &v) != 1) v = 0; fclose(f); } return v; };
    FineErosion m; m.s = s;
    FineInputs from = FineInputs::Of(r, cfg); from.move = &mv;
    std::unique_ptr<ReachBook> book; if (s.river == 2) { book = std::make_unique<ReachBook>(r, cfg, s, mv, list); from.book = book.get(); }
    if (!m.load(from, cfg)) return false;
    const double at = load1();
    m.run(); m.pond();
    if (const size_t n = m.strays()) { printf("%s: %zu nodes are not the same reach's here and in its own window\n", s.name.c_str(), n); return false; }
    const double km2 = m.worked / 10000.0; int over = 0; for (const auto& u : m.units) over += u.cutOff;
    printf("%s: seed %llu, box %d m at %lld %lld, %d steps, cut %d, uplift %d by rule %d, split %d, corner %d, flat %d, hold %d, cross %d; %zu units, %.2f km2 (largest %.2f), %d reach over the window's edge\n", s.name.c_str(), (unsigned long long)cfg.seed, s.box,
           (long long)s.atX, (long long)s.atY, s.steps, s.cut, s.uplift, s.rule, s.split, s.corner, s.flat, s.hold, s.cross, m.units.size(), km2, m.units.empty() ? 0 : std::max_element(m.units.begin(), m.units.end(), [](auto& a, auto& b) { return a.nodes < b.nodes; })->nodes / 10000.0, over);
    int longest = 0; for (const auto& u : m.units) longest = std::max({ longest, u.x1 - u.x0, u.y1 - u.y0 });
    int64_t filled = 0; int32_t most = 0; for (int y = m.by; y < m.by + m.bh; ++y) for (int x = m.bx; x < m.bx + m.bw; ++x) { const size_t c = (size_t)y * m.W + x; if (m.type[c] == FineErosion::kOut) continue; filled += m.h[c] - m.first[c] > 8000; most = std::max(most, m.h[c] - m.first[c]); }
    printf("%s: raised by over 8 m: %lld nodes, most %.1f m\n", s.name.c_str(), (long long)filled, most / 1000.0);
    int32_t dry = 0; int64_t over2 = 0, silted = 0; for (int y = m.by; y < m.by + m.bh; ++y) for (int x = m.bx; x < m.bx + m.bw; ++x) { const size_t c = (size_t)y * m.W + x; if (m.type[c] == FineErosion::kOut) continue; const int32_t up = m.h[c] - m.first[c]; if (s.cap && m.top[c] > m.first[c] + s.cap) ++silted; else dry = std::max(dry, up); over2 += up > 2000; }
    printf("%s: raised by over 2 m: %lld nodes; most where the river laid no silt over the cap: %.2f m (%lld nodes where it did)\n", s.name.c_str(), (long long)over2, dry / 1000.0, (long long)silted);
    if (most > 1000000) { printf("%s: the ground blew up\n", s.name.c_str()); return false; }
    printf("%s: the longest unit spans %d m (margin %d m)\n", s.name.c_str(), longest * 10, FineErosion::kMargin);
    for (const auto& u : m.units) if (u.cutOff) printf("%s: unit %d of %zu nodes spans %lld %lld to %lld %lld m%s\n", s.name.c_str(), u.label, u.nodes, (long long)(m.i0 + u.x0) * 10, (long long)(m.j0 + u.y0) * 10, (long long)(m.i0 + u.x1) * 10, (long long)(m.j0 + u.y1) * 10, u.cutOff ? ", over the window's edge" : "");
    if (s.river == 1) {
        const MovingRiver& v = m.river; int rises = 0; int64_t len = 0; for (size_t k = 0; k + 1 < v.line.size(); ++k) { rises += v.line[k + 1].z > v.line[k].z; len += v.seg((int)k); }
        const auto u = std::find_if(m.units.begin(), m.units.end(), [&](const FineErosion::Unit& a) { return a.label == m.mine_; });
        printf("%s: river: width %lld m, %d steps, line %.2f km, levels %.1f to %.1f m, %d rises, %zu cut-offs, %zu rivers come in; its unit %.2f km2%s; the river's share %.2f s wall\n", s.name.c_str(), (long long)v.width, v.s.steps, len / 1024e3,
               v.line[0].z / 1000.0, v.line.back().z / 1000.0, rises, v.loops.size(), m.inflow.size(), u == m.units.end() ? 0 : u->nodes / 10000.0, u == m.units.end() || u->cutOff ? " (NOT WHOLE)" : "", m.tRiver);
    }
    double sum = 0; for (double c : m.cpu) sum += c;
    printf("%s: %.3f s wall per km2 on %d threads (%.2f s in all, load %.0f of 64); thread s per km2: inputs %.4f, flood %.4f, route %.4f, cut %.4f, slides %.4f, sum %.4f; labels %.2f s and closing %.3f s wall over the window and box\n", s.name.c_str(), m.wall / km2, m.threads, m.wall, at,
           m.cpu[0] / km2, m.cpu[1] / km2, m.cpu[2] / km2, m.cpu[3] / km2, m.cpu[4] / km2, sum / km2, m.tLabels, m.tClose);
    int64_t ch = 0, up = 0; size_t n = 0;
    for (int y = m.by; y < m.by + m.bh; ++y) for (int x = m.bx; x < m.bx + m.bw; ++x) { const size_t c = (size_t)y * m.W + x; if (m.type[c] == FineErosion::kOut) continue; ++n; ch += m.h[c] - m.first[c]; up += m.riseAt((m.i0 + x) * 10, (m.j0 + y) * 10); }
    printf("%s: mean change %.2f m, uplift field %.2f m; hash %016llx\n", s.name.c_str(), ch / 1000.0 / std::max<size_t>(1, n), up / 1000.0 / std::max<size_t>(1, n), (unsigned long long)m.hashBox(m.bx, m.by, m.bw, m.bh));
    const Field* today = r.fields.count("creek5.height") ? &r.fields.at("creek5.height") : nullptr;
    if (today) m.heights("today", [&](int x, int y) { return today->sample((m.i0 + x) * 10, (m.j0 + y) * 10); });
    if (r.fields.count("fine10.height")) { // the layer is the same pass with the settings as they stand
        const Field& f = r.fields.at("fine10.height"); size_t other = 0;
        for (int y = m.by; y < m.by + m.bh; ++y) for (int x = m.bx; x < m.bx + m.bw; ++x) other += f.at(m.i0 + x, m.j0 + y) != m.h[(size_t)y * m.W + x];
        printf("%s: %zu nodes of %zu differ from layer fine10\n", s.name.c_str(), other, (size_t)m.bw * m.bh);
    }
    m.heights("start", [&](int x, int y) { return m.first[(size_t)y * m.W + x]; }); m.heights("after", [&](int x, int y) { return m.h[(size_t)y * m.W + x]; });
    int64_t dr[6] = {}; for (const auto& u : m.units) for (int k = 0; k < 6; ++k) dr[k] += u.draws[k];
    printf("%s: draws of 0.2 to 10 ha: %lld links, %.1f%% diagonal, %.1f%% start a straight run of 6; %.1f%% of the diagonal ones have a bead over 0.1 m, mean %.2f m\n", s.name.c_str(), (long long)dr[0], 100.0 * dr[2] / std::max<int64_t>(1, dr[0]), 100.0 * dr[1] / std::max<int64_t>(1, dr[0]), 100.0 * dr[3] / std::max<int64_t>(1, dr[2]), dr[4] / 1000.0 / std::max<int64_t>(1, dr[2]));
    m.rims(m.first, "before"); m.rims(m.h, "after");
    m.beds("before", [&](int x, int y) { return m.first[(size_t)y * m.W + x]; });
    m.beds("after", [&](int x, int y) { return m.h[(size_t)y * m.W + x]; });
    for (const char* n : { "gully10.height", "weather5.height" }) if (r.fields.count(n)) { const Field& f = r.fields.at(n); m.beds(n, [&](int x, int y) { return f.sample((m.i0 + x) * 10, (m.j0 + y) * 10); }); }
    if (!cfg.dir.empty()) { m.save(cfg.dir); m.section(r, cfg.dir); }
    bool good = true;
    if (s.river) for (size_t k = 0; k + 1 < m.river.line.size(); ++k) good &= m.river.line[k + 1].z <= m.river.line[k].z; // water never rises
    if (!s.check) return good;
    auto units = [](const FineErosion& a) { std::map<int32_t, uint64_t> v; for (const auto& u : a.units) if (!u.cutOff) v[u.label] = u.hash; return v; };
    const auto mine = units(m);
    for (int k = 0; k < 3; ++k) {
        FineErosion b; b.s = s; Config c = cfg; c.threads = k == 0 ? 1 : 8; b.backwards = k == 1;
        if (k == 2) { b.s.atX += 700; b.s.atY -= 430; }
        FineInputs in = from; std::unique_ptr<ReachBook> again; if (s.river == 2 && k == 0) { again = std::make_unique<ReachBook>(r, c, s, mv, list); in.book = again.get(); } // the reaches worked again, one after another
        if (!b.load(in, c)) return false;
        b.run(); b.pond(); good &= !b.strays();
        size_t same = 0, differ = 0; for (const auto& [l, v] : units(b)) { auto it = mine.find(l); if (it != mine.end()) ++(it->second == v ? same : differ); }
        const int dx = k == 2 ? 70 : 0, dy = k == 2 ? 43 : 0, w = m.bw - dx, d = m.bh - dy; // the ground the two boxes share
        const bool ground = m.hashBox(m.bx + dx, m.by, w, d) == b.hashBox(b.bx, b.by + dy, w, d) && m.hashBox(m.bx + dx, m.by, w, d, &m.lakes) == b.hashBox(b.bx, b.by + dy, w, d, &b.lakes);
        printf("%s: %s: %zu units the same, %zu differ; ground of the box %s\n", s.name.c_str(), k == 0 ? "1 thread" : k == 1 ? "8 threads, units in reverse" : "8 threads, box moved by 700 -430 m", same, differ, ground ? "the same" : "DIFFERS");
        good &= !differ && ground;
    }
    // The river's place named from elsewhere, and only the box itself asked for: the reach is the river's own, so the shared ground stays the same.
    if (s.river == 2 && list) { // the stack built for the box and its margin only, the reaches' ground run for them
        const int64_t e = s.box / 2 + FineErosion::kMargin + 100; const Box& w = cfg.world; Config c = cfg; c.dir.clear();
        c.area = { std::max(w.x0, s.atX - e), std::max(w.y0, s.atY - e), std::min(w.x1, s.atX + e), std::min(w.y1, s.atY + e) };
        std::vector<Layer> l = *list; while (!l.empty() && l.back().name != "course10") l.pop_back();
        const Result small = stack::Run(l, c); if (!small.ok) return false;
        ReachBook own(small, c, s, mv, &l); FineErosion b; b.s = s; FineInputs in = FineInputs::Of(small, c); in.move = &mv; in.book = &own;
        if (!b.load(in, c)) return false;
        b.run(); b.pond();
        size_t high = 0, water = 0; for (int y = 0; y < m.bh; ++y) for (int x = 0; x < m.bw; ++x) { const size_t p = (size_t)(m.by + y) * m.W + m.bx + x, q = (size_t)(b.by + y) * b.W + b.bx + x; high += m.h[p] != b.h[q]; water += m.lakes[p] != b.lakes[q]; }
        printf("%s: stack built for the box alone: of %zu nodes %zu differ in height, %zu in standing water; %zu strays%s\n", s.name.c_str(), (size_t)m.bw * m.bh, high, water, b.strays(), high || water || b.strays() ? ": DIFFERS" : "");
        good &= !high && !water && !b.strays();
    }
    if (s.river == 1) for (int k = 0; k < 2; ++k) {
        const char* what = k ? "area asked for cut to the box" : "box and river's place moved by 700 -430 m";
        FineErosion b; b.s = s; Config c = cfg; c.threads = 8; MovingSettings to = mv; FineInputs in = from; in.move = &to; in.cfg = &c;
        if (!k) { b.s.atX += 700; b.s.atY -= 430; to.atX += 700; to.atY -= 430; }
        else c.area = { std::max(cfg.area.x0, s.atX - s.box / 2), std::max(cfg.area.y0, s.atY - s.box / 2), std::min(cfg.area.x1, s.atX + s.box / 2), std::min(cfg.area.y1, s.atY + s.box / 2) };
        if (!b.load(in, c)) { printf("%s: %s: no reach: DIFFERS\n", s.name.c_str(), what); good = false; continue; }
        b.run(); b.pond();
        const int dx = k ? 0 : 70, dy = k ? 0 : 43, w = m.bw - dx, d = m.bh - dy;
        size_t high = 0, water = 0;
        for (int y = 0; y < d; ++y) for (int x = 0; x < w; ++x) {
            const size_t p = (size_t)(m.by + y) * m.W + m.bx + dx + x, q = (size_t)(b.by + dy + y) * b.W + b.bx + x;
            high += m.h[p] != b.h[q]; water += m.lakes[p] != b.lakes[q];
        }
        printf("%s: %s: of %zu nodes %zu differ in height, %zu in standing water%s\n", s.name.c_str(), what, (size_t)w * d, high, water, high || water ? ": DIFFERS" : "");
        good &= !high && !water;
    }
    return good;
}

// What weather5 needs of a worked reach: the moved river's bed, on 5 m nodes. v: its box, height, flow (m2) and stream are filled already.
// area: rivers25's; most: weather5's bed_mm. The river's own bed (a parabola by Manning's depth, moving_river.h) goes down by the same
// parabola, nothing at the water's edge, in the middle by the depth weather5 gives this flow, but the sides under water never steeper
// than 1 in 2: narrow places stay shallower. Along the river the bed never rises: a place is no deeper than what lies below it allows.
// At an end with the river's old channel beyond it, over kBlend m, the cut goes to the one weather5 makes there.
inline void CutReachBed(const FineErosion& m, const Field& area, uint64_t seed, int64_t most, MovedReach& v) {
    constexpr int64_t kBlend = 200, U = MovingRiver::U;
    const auto& line = m.river.line; const int n = (int)line.size();
    const int w = 2 * v.w, h = 2 * v.h;
    v.kind.assign((size_t)w * h, MovedReach::kElsewhere); v.cut.assign((size_t)w * h, 0); v.near.assign((size_t)w * h, INT32_MIN);
    auto mine = [&](int x, int y) { return x >= 0 && y >= 0 && x < v.w && y < v.h && m.label[(size_t)(m.by + y) * m.W + m.bx + x] == m.mine_; };
    for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) {
        const int a = std::min((x + 1) / 2, v.w - 1), b = std::min((y + 1) / 2, v.h - 1); if (!mine(a, b)) continue;
        bool stream = false;
        for (int q = -1; q <= 1; ++q) for (int p = -1; p <= 1; ++p) if (mine(a + p, b + q)) stream |= v.flow[(size_t)(b + q) * v.w + a + p] >= 500000;
        v.kind[(size_t)y * w + x] = stream ? MovedReach::kStream : MovedReach::kGround;
    }
    if (n < 2) return;
    std::vector<int64_t> at(n, 0), bed(n), cut(n); // at: m from the top
    for (int k = 1; k < n; ++k) at[k] = at[k - 1] + (int64_t)Isqrt((uint64_t)((line[k].x - line[k - 1].x) * (line[k].x - line[k - 1].x) + (line[k].y - line[k - 1].y) * (line[k].y - line[k - 1].y))) ;
    for (auto& a : at) a /= U;
    auto beyond = [&](const MovingRiver::Point& p) { // the old channel's cut where the reach ends; -1: it ends at the sea or the world's edge
        const int64_t x = p.x / U, y = p.y / U;
        if (p.z <= 0 || x < m.in.world.x0 + 50 || y < m.in.world.y0 + 50 || x > m.in.world.x1 - 50 || y > m.in.world.y1 - 50) return (int64_t)-1;
        int32_t a = 0; for (int q = -1; q <= 1; ++q) for (int k = -1; k <= 1; ++k) a = std::max(a, area.sample(x + 20 * k, y + 20 * q)); // the line stands a little off it
        return a >= 500 ? PooledBed(a, most, x, y, seed) : (int64_t)-1;
    };
    const int64_t top = beyond(line[0]), foot = beyond(line[n - 1]);
    for (int k = 0; k < n; ++k) {
        const int64_t own = MovingRiver::Depth(line[k]), half = line[k].half / 64; // mm, dm
        int64_t want = std::min(BedDepth(line[k].area, most), std::max<int64_t>(0, half * 25 - own));
        if (top >= 0 && at[k] < kBlend) want = top + (want - top) * at[k] / kBlend;
        if (foot >= 0 && at[n - 1] - at[k] < kBlend) want = foot + (want - foot) * (at[n - 1] - at[k]) / kBlend;
        const int64_t was = line[k].z - own;
        bed[k] = std::max(was - want, std::min<int64_t>(was, 100)); // not under the sea: there the game draws the sea's level
    }
    for (int k = n - 2; k >= 0; --k) bed[k] = std::max(bed[k], bed[k + 1]);
    for (int k = 0; k < n; ++k) cut[k] = line[k].z - MovingRiver::Depth(line[k]) - bed[k]; // below 0: the pass's own bed rose here
    std::vector<int32_t> best((size_t)w * h, INT32_MAX);
    for (int k = 0; k + 1 < n; ++k) {
        const auto &a = line[k], &b = line[k + 1];
        const int64_t ax = a.x * 10 / U, ay = a.y * 10 / U, vx = b.x * 10 / U - ax, vy = b.y * 10 / U - ay, len2 = std::max<int64_t>(1, vx * vx + vy * vy), C = 50;
        const int64_t far = std::max(a.half, b.half) / 64 + MovedReach::kBeside, i5 = 2 * v.i0, j5 = 2 * v.j0;
        const int64_t x1 = std::max<int64_t>(0, FloorDiv(std::min(ax, ax + vx) - far, C) - i5), x2 = std::min<int64_t>(w - 1, FloorDiv(std::max(ax, ax + vx) + far, C) + 1 - i5);
        const int64_t y1 = std::max<int64_t>(0, FloorDiv(std::min(ay, ay + vy) - far, C) - j5), y2 = std::min<int64_t>(h - 1, FloorDiv(std::max(ay, ay + vy) + far, C) + 1 - j5);
        for (int64_t y = y1; y <= y2; ++y) for (int64_t x = x1; x <= x2; ++x) {
            const size_t c = (size_t)(y * w + x); if (v.kind[c] == MovedReach::kElsewhere) continue;
            const int64_t px = (i5 + x) * C - ax, py = (j5 + y) * C - ay, u = std::clamp<int64_t>(px * vx + py * vy, 0, len2);
            const int64_t qx = px - vx * u / len2, qy = py - vy * u / len2, d = Root40(qx * qx + qy * qy);
            if (d >= best[c]) continue;
            const int64_t half = (a.half + (int64_t)(b.half - a.half) * u / len2) / 64; if (d > half + MovedReach::kBeside) continue;
            best[c] = (int32_t)d; v.near[c] = line[std::max(0, k - 1)].z; // the highest level a river node beside this one can have
            if (d < half) { v.kind[c] = MovedReach::kRiver; v.cut[c] = (int32_t)((cut[k] + (cut[k + 1] - cut[k]) * u / len2) * (half * half - d * d) / (half * half)); }
            else if (v.kind[c] == MovedReach::kRiver) { v.kind[c] = MovedReach::kGround; v.cut[c] = 0; }
        }
    }
    // Beside a side stream (`stream`, also in a drawn channel, whose ground is not the pass's): the old cut reaches past its water, so the dry points
    // near it keep the highest level near them: within 20 m, as far as the export carries a level out. Not the stream itself: its nodes, and the
    // points half way between two of them. Between two at a corner too: there its water runs through. A point half way from a stream's node to a dry
    // one keeps to that node's own bed (0.3 m under its level): the shore is beyond it, and round a corner the water often runs over two such points.
    if (v.stream.size() != (size_t)v.w * v.h) return;
    auto level = [&](int a, int b) { return a < 0 || b < 0 || a >= v.w || b >= v.h ? INT32_MIN : std::max(v.stream[(size_t)b * v.w + a], v.level[(size_t)b * v.w + a]); };
    auto wet = [&](int a, int b) { return level(a, b) != INT32_MIN; };
    for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) {
        const int a = x / 2, b = y / 2, p = x % 2, q = y % 2; const size_t c = (size_t)y * w + x;
        if (v.kind[c] == MovedReach::kRiver || (wet(a, b) && wet(a + p, b + q)) || (p && q && wet(a + 1, b) && wet(a, b + 1))) continue;
        if (p + q == 1 && wet(a, b) != wet(a + p, b + q)) {
            const size_t end = (size_t)(wet(a, b) ? b : b + q) * v.w + (wet(a, b) ? a : a + p);
            if (v.stream[end] != INT32_MIN) { v.near[c] = std::max(v.near[c], v.stream[end] - 300); continue; }
        }
        for (int t = b - 2 + q; t <= b + 2; ++t) for (int s = a - 2 + p; s <= a + 2; ++s)
            if (s >= 0 && t >= 0 && s < v.w && t < v.h) v.near[c] = std::max(v.near[c], v.stream[(size_t)t * v.w + s]);
    }
}

// The level of the other water in a worked reach's window, by node: a drawn channel's is course10's (where the reach has not left it), a side
// river's of 1 km2 and more course10's least depth over the bed the pass left it. INT32_MIN: none.
inline std::vector<int32_t> StreamLevels(const FineErosion& m, const Field& drawn) { // drawn: course10.water
    std::vector<int32_t> stream(m.h.size(), INT32_MIN);
    // The drawn channel goes by its nearest 25 m node, the reach's own ones too: past the reach's end a node or two of it had no water between
    // the river and the channel it goes on in. There, on beyond the end along the line, it keeps the drawn level, at most (at the top: at least) the end's.
    const auto& line = m.river.line; const int n = (int)line.size(); constexpr int64_t U = MovingRiver::U;
    auto beyond = [&](size_t g, int32_t level) {
        const int64_t x = (m.i0 + (int64_t)(g % m.W)) * 10 * U, y = (m.j0 + (int64_t)(g / m.W)) * 10 * U;
        for (const bool foot : { true, false }) {
            if (n < 5) break;
            const auto &e = foot ? line[n - 1] : line[0], &b = foot ? line[n - 5] : line[4]; const int64_t dx = x - e.x, dy = y - e.y;
            if (dx * dx + dy * dy < 50 * U * 50 * U && dx * (e.x - b.x) + dy * (e.y - b.y) > 0) return foot ? std::min(level, e.z) : std::max(level, e.z);
        }
        return INT32_MIN;
    };
    for (size_t g = 0; g < stream.size(); ++g)
        if (m.type[g] == FineErosion::kOut && !m.moved[g] && m.h[g] > 0 && drawn.at(m.i0 + (int64_t)(g % m.W), m.j0 + (int64_t)(g / m.W)) < 0) stream[g] = m.level[g];
        else if (m.type[g] == FineErosion::kOut && m.moved[g] && !m.wet0[g] && m.h[g] > 0) stream[g] = beyond(g, m.level[g]);
    for (const auto& a : m.left) if (a.type != FineErosion::kOut && m.area[a.g] >= 1000000 && m.h[a.g] > 0) stream[a.g] = m.h[a.g] + 300;
    // Where a stream steps over a corner, the node in the corner often lies under the upper node's water: it runs down over that node too, at the least
    // depth, never over the upper node's level. Else the water ended upright beside it. Not beside the river itself: its banks are its own.
    std::vector<uint8_t> river(stream.size(), 0); for (const auto& a : m.left) river[a.g] = a.type == FineErosion::kOut;
    const std::vector<int32_t> was(stream);
    for (const auto& g : m.worn.at) stream[g] = m.h[g] + 300; // a worn corner lies level with the upper node: so does its water, at the river too
    for (int y = 1; y + 1 < m.D; ++y) for (int x = 1; x + 1 < m.W; ++x) {
        const size_t g = (size_t)y * m.W + x; if (stream[g] != INT32_MIN || river[g] || m.h[g] <= 0 || m.type[g] == FineErosion::kOut) continue;
        const size_t side[4] = { g + 1, g + m.W, g - 1, g - m.W }; int32_t upper = INT32_MIN; bool beside = false;
        for (const size_t o : side) beside |= river[o] != 0;
        for (int k = 0; k < 4 && !beside; ++k) if (const int32_t a = was[side[k]], b = was[side[(k + 1) % 4]]; a != INT32_MIN && b != INT32_MIN && a != b) upper = std::max({ upper, a, b });
        if (upper != INT32_MIN && upper - m.h[g] > 100) stream[g] = std::min(upper, m.h[g] + 300);
    }
    return stream;
}

// Layer fine10. A region solve: the frame hands it the area with kMargin round it; whole units only are worked on, so the
// area asked for changes nothing. Outputs: height mm (the bed under water), loose mm, flow m2 (rain-weighted, 0 in rivers).
inline void Fine(const Tile& t) {
    const int H = t.halo, S = t.stride;
    Field f[8 + kColumnFields]; // height, water, area, down, lake, uplift, rain, deep, the rock column
    for (int k = 0; k < 8 + kColumnFields; ++k) {
        Field& g = f[k]; const int32_t* from = t.inputs[(size_t)k];
        if (k >= 2 && k <= 4) { // back to the 25 m nodes; each has a 10 m node within 5 m, which was read there
            g.cell = 25; g.i0 = FloorDiv((t.i0 - H) * 10 + 24, 25); g.j0 = FloorDiv((t.j0 - H) * 10 + 24, 25);
            g.w = (int)(FloorDiv((t.i0 + t.w + H - 1) * 10, 25) - g.i0) + 1; g.h = (int)(FloorDiv((t.j0 + t.h + H - 1) * 10, 25) - g.j0) + 1;
            g.v.resize((size_t)g.w * g.h);
            for (int y = 0; y < g.h; ++y) for (int x = 0; x < g.w; ++x) g.v[(size_t)y * g.w + x] = from[(size_t)(FloorDiv((g.j0 + y) * 25 + 5, 10) - t.j0 + H) * S + (size_t)(FloorDiv((g.i0 + x) * 25 + 5, 10) - t.i0 + H)];
        } else { g.cell = 10; g.i0 = t.i0 - H; g.j0 = t.j0 - H; g.w = S; g.h = t.h + 2 * H; g.v.assign(from, from + (size_t)S * g.h); }
    }
    FineInputs in; in.H = &f[0]; in.Wa = &f[1]; in.A = &f[2]; in.dn = &f[3]; in.L = &f[4]; in.Up = &f[5]; in.Ra = &f[6]; in.De = &f[7]; in.world = { t.x0, t.y0, t.x1, t.y1 };
    for (int k = 0; k < kColumnFields; ++k) in.F[k] = &f[8 + k];
    FineErosion m; m.s.steps = t.set[0]; m.s.cut = t.set[1]; m.s.sweeps = t.set[2]; m.s.creep = t.set[3]; m.s.corner = t.set[4]; m.s.span = t.set[5]; m.s.bend = t.set[6]; m.s.cap = t.set[7]; m.s.outlet = t.set[8]; m.s.stream = t.set[9]; m.s.edge = t.set[10]; m.s.clear = t.set[11];
    m.load(in, t.i0, t.j0, t.w, t.h, t.seed, t.threads); m.run();
    int over = 0; for (const auto& u : m.units) over += u.cutOff;
    if (over) printf("fine10: %d units reach over the margin of %d m: their ground depends on the area asked for\n", over, FineErosion::kMargin);
    for (int y = 0; y < t.h; ++y) for (int x = 0; x < t.w; ++x) {
        const size_t o = (size_t)y * t.w + x, c = (size_t)(m.by + y) * m.W + m.bx + x;
        t.out(0)[o] = m.h[c]; t.out(1)[o] = m.sed[c]; t.out(2)[o] = m.area[c];
        if (const int64_t q = Moved().find(t.i0 + x, t.j0 + y); q >= 0) { t.out(0)[o] = Moved().height[q]; t.out(1)[o] = Moved().sed[q]; t.out(2)[o] = Moved().flow[q]; }
    }
}

inline Layer FineLayer() {
    const FineSettings s;
    Layer l; l.name = "fine10"; l.version = 11; l.cell = 10; l.halo = FineErosion::kMargin / 10; l.kind = Kind::Solve; l.cpu = Fine;
    l.in = { "height", "water", "area", "down", "lake", "uplift", "rain", "deep" };
    for (const char* n : kColumnName) l.in.push_back(n);
    l.nearest = { "area", "down", "lake" };
    l.out = { { "height", "mm" }, { "loose", "mm loose" }, { "flow", "m2" } };
    l.settings = { { "steps", s.steps }, { "cut", s.cut }, { "sweeps", s.sweeps }, { "creep", s.creep }, { "corner", s.corner }, { "span", s.span }, { "bend", s.bend }, { "cap", s.cap }, { "outlet", s.outlet }, { "stream", s.stream }, { "edge", s.edge }, { "clear", s.clear } };
    return l;
}

} // namespace stack

#endif // STACK_FINE_EROSION_H

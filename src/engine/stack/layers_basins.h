#ifndef STACK_LAYERS_BASINS_H
#define STACK_LAYERS_BASINS_H

// (#2516 new stack, boards 11295, 11297) Layer 4 by whole drainage basins of the parent level, with FIXED DIVIDES and
// LAID-IN COURSES. Every finer node has a basin label from the parent's flow tree; it drains only to a node of the same
// label or to the sea, in one solve of everything as much as in a solve of one basin, so the two are the same calculation.
// Where the finer ground is resampled from the level before, corners of another basin are read from the parent skeleton,
// for the same reason. Before the steps the level's ground is lowered along the parent level's rivers, drawn as rounded
// lines through its nodes.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <deque>
#include <functional>
#include <unordered_map>
#include "layers_region.h"

namespace stack {

// Cure fields (board 11309):
// pinch: pinch the bed at the corners; jitter: node jitter in mm; rough: rough ground
// refine: move the divide at every level by a local rule (see SolveBasins), band m, steps
// margin: 0 = as SolveWindow; whole: the last level in the first level's window (the reference)
// noNear: never build the 900 m neighbours (phase one)
// storeWindow: first level per basin once, stored (SolveBasinsEntry)
// coast (15484): the label's sea/land line follows the skeleton's smooth height at every level, not the nearest skeleton node
struct Cure { int pinch = 0, jitter = 400, rough = 0, refine = 0, band = 200, steps = 16, margin = 0, whole = 0, noNear = 0, storeWindow = 0, coast = 0; };
inline constexpr int kStoreTileDefault = 64; // tile, in skeleton nodes, for grouped first levels when storeWindow is on

// mask grown by r cells in every direction (a square), by rows and then by columns.
inline std::vector<uint8_t> Grow(const std::vector<uint8_t>& mask, int W, int D, int r) {
    std::vector<uint8_t> wide(mask.size(), 0), out(mask.size(), 0);
    for (int y = 0; y < D; ++y)
        for (int x = 0, last = INT32_MIN / 2; x < W + r; ++x) { // last: the newest set cell seen
            if (x < W && mask[(size_t)y * W + x]) last = x;
            if (x >= r && x - r < W) wide[(size_t)y * W + x - r] = last >= x - 2 * r;
        }
    for (int x = 0; x < W; ++x)
        for (int y = 0, last = INT32_MIN / 2; y < D + r; ++y) {
            if (y < D && wide[(size_t)y * W + x]) last = y;
            if (y >= r && y - r < D) out[(size_t)(y - r) * W + x] = last >= y - 2 * r;
        }
    return out;
}

// The ruler of board 11353 on a tree of cells: how far downstream of a river cell do the river's cells stay within one cell
// of some straight line (a strip two cells wide, whatever its direction). Only stretches of 500 m and more are returned,
// longest first.
struct Stretch { double length; std::vector<size_t> cells; };
inline std::vector<Stretch> StraightRuns(int W, int cell, const std::vector<int32_t>& rcv, const std::vector<uint8_t>& river, int strip = 0) { // strip: m, 0 = two cells
    const int A = 720; // a quarter of a degree; a 1 km run has about 3 degrees of play
    std::vector<double> cs(A), sn(A);
    for (int a = 0; a < A; ++a) { cs[a] = std::cos(3.14159265358979323846 * a / A); sn[a] = std::sin(3.14159265358979323846 * a / A); }
    std::vector<Stretch> out;
    std::vector<int> alive; std::vector<double> lo(A), hi(A);
    for (size_t k = 0; k < river.size(); ++k) {
        if (!river[k]) continue;
        const double fx = (double)(k % W) * cell, fy = (double)(k / W) * cell;
        alive.resize(A);
        for (int a = 0; a < A; ++a) { alive[a] = a; lo[a] = hi[a] = fx * cs[a] + fy * sn[a]; }
        Stretch s{ 0, { k } };
        for (size_t q = k; rcv[q] >= 0 && river[rcv[q]];) {
            q = rcv[q];
            const double x = (double)(q % W) * cell, y = (double)(q / W) * cell;
            size_t keep = 0;
            for (const int a : alive) {
                const double v = x * cs[a] + y * sn[a];
                lo[a] = std::min(lo[a], v); hi[a] = std::max(hi[a], v);
                if (hi[a] - lo[a] <= (strip ? strip : 2 * cell) + 0.001) alive[keep++] = a;
            }
            alive.resize(keep);
            if (!keep) break;
            s.cells.push_back(q);
            s.length = std::hypot(x - fx, y - fy);
        }
        if (s.length >= 500) out.push_back(std::move(s));
    }
    std::sort(out.begin(), out.end(), [](const Stretch& a, const Stretch& b) { return a.length != b.length ? a.length > b.length : a.cells[0] < b.cells[0]; });
    return out;
}

// A level's flow tree, as the next one reads it: nodes from (i0, j0) of its cell size.
struct Tree {
    int cell = 0, W = 0, D = 0; int64_t i0 = 0, j0 = 0;
    std::vector<int32_t> rcv, level; // receiver (-1: none), water level mm
    std::vector<int64_t> area;       // m2 rain-weighted
};

// fn(x, y, z) along the rounded line of every river link (2 km2 and more) of the tree: x, y in m, z the level there.
template <class F>
inline void Courses(const Tree& t, int fine, const Cure& cure, uint64_t seed, F&& fn) {
    const size_t N = t.rcv.size();
    std::vector<int32_t> donor(N, -1); // the largest river into each node
    for (size_t k = 0; k < N; ++k) {
        const int32_t r = t.rcv[k];
        if (r >= 0 && (donor[r] < 0 || t.area[k] > t.area[donor[r]])) donor[r] = (int32_t)k;
    }
    for (size_t k = 0; k < N; ++k) {
        const int32_t r = t.rcv[k];
        if (r < 0 || t.area[k] < 2000000) continue;
        const int32_t node[4] = { donor[k] >= 0 ? donor[k] : (int32_t)k, (int32_t)k, r, t.rcv[r] >= 0 ? t.rcv[r] : r };
        std::array<int64_t, 4> x, y;
        for (int m = 0; m < 4; ++m) {
            const int64_t i = t.i0 + node[m] % t.W, j = t.j0 + node[m] / t.W;
            int64_t ox, oy; NodeSpot(i, j, t.cell, cure.jitter, seed, ox, oy);
            x[m] = i * t.cell + ox; y[m] = j * t.cell + oy;
        }
        const int n = (int)(3 * (std::abs(x[2] - x[1]) + std::abs(y[2] - y[1])) / fine) + 1;
        for (int q = 0; q <= n; ++q) {
            int64_t px, py; RoundedPoint(x, y, q, n, px, py);
            fn(px, py, (int32_t)(t.level[k] + (int64_t)(t.level[r] - t.level[k]) * q / n), k);
        }
    }
}

// The rectangle of skeleton nodes of one basin.
struct Rect4 { int i0, j0, i1, j1; };

struct Parent {
    const Skeleton* s = nullptr;
    std::vector<int32_t> label;          // per skeleton node: its basin's mouth node, -1: sea
    std::vector<Rect4> rect;             // by label; unused entries are empty (i1 < 0)
    std::vector<int32_t> seaParent;      // BFS parent over sea nodes from the open sea (-1: open sea, -2: land or unreachable)
    std::vector<int32_t> mouths;         // distinct labels that are sea nodes (basin mouths)
    std::vector<std::pair<int32_t, int32_t>> links; // marked links once: mouth-chain nodes to their parent, index order
    std::vector<int32_t> inland;                    // sea nodes with no way to the open sea, index order
};

inline Parent MakeParent(const Skeleton& s) {
    Parent p; p.s = &s;
    const size_t N = s.rcv.size();
    p.label.assign(N, -2);
    std::vector<int32_t> path;
    auto land = [&](int32_t n) { return !s.sea[n]; }; // a low node inland is land and has a basin
    for (size_t k = 0; k < N; ++k) {
        int32_t a = (int32_t)k; path.clear();
        if (!land(a)) { p.label[a] = -1; continue; }
        while (p.label[a] == -2 && s.rcv[a] >= 0 && land(s.rcv[a])) { path.push_back(a); a = s.rcv[a]; }
        // the basin is named by the sea node the river ends in, or by its last node (the world's edge)
        const int32_t e = p.label[a] != -2 ? p.label[a] : s.rcv[a] >= 0 ? s.rcv[a] : a;
        p.label[a] = e; for (int32_t q : path) p.label[q] = e;
    }
    p.rect.assign(N, Rect4{ INT32_MAX, INT32_MAX, -1, -1 });
    for (size_t k = 0; k < N; ++k) {
        const int32_t l = p.label[k]; if (l < 0) continue;
        const int i = (int)(k % s.W), j = (int)(k / s.W);
        Rect4& q = p.rect[l]; q = { std::min(q.i0, i), std::min(q.j0, j), std::max(q.i1, i), std::max(q.j1, j) };
    }
    // Mouth links (15610 pt 5, 15624 pt 3): open sea = a sea node whose eight neighbours are all sea, or a node on
    // the world's edge. Breadth-first over sea nodes (8 neighbours, lowest index first) from every open sea node.
    p.seaParent.assign(N, -2);
    std::deque<int32_t> q;
    for (int32_t k = 0; k < (int32_t)N; ++k) {
        if (!s.sea[(size_t)k]) continue;
        const int i = k % s.W, j = k / s.W;
        bool open = i == 0 || j == 0 || i == s.W - 1 || j == s.D - 1;
        if (!open) for (int dj = -1; dj <= 1 && open; ++dj) for (int di = -1; di <= 1; ++di) {
            if (!di && !dj) continue;
            const int ni = i + di, nj = j + dj;
            if (ni < 0 || nj < 0 || ni >= s.W || nj >= s.D || !s.sea[(size_t)nj * s.W + ni]) { open = false; break; }
        }
        if (open) { p.seaParent[(size_t)k] = -1; q.push_back(k); }
    }
    while (!q.empty()) {
        const int32_t k = q.front(); q.pop_front();
        std::vector<int32_t> nb;
        for (int dj = -1; dj <= 1; ++dj) for (int di = -1; di <= 1; ++di) {
            if (!di && !dj) continue;
            const int ni = k % s.W + di, nj = k / s.W + dj;
            if (ni < 0 || nj < 0 || ni >= s.W || nj >= s.D) continue;
            const int32_t o = nj * s.W + ni;
            if (s.sea[(size_t)o] && p.seaParent[(size_t)o] == -2) nb.push_back(o);
        }
        std::sort(nb.begin(), nb.end());
        for (const int32_t o : nb) { p.seaParent[(size_t)o] = k; q.push_back(o); }
    }
    std::vector<uint8_t> seen(N, 0);
    for (size_t k = 0; k < N; ++k) {
        const int32_t l = p.label[k];
        if (l >= 0 && s.sea[(size_t)l] && !seen[(size_t)l]) { seen[(size_t)l] = 1; p.mouths.push_back(l); }
    }
    // Marked links once, in index order (15624 cost, 15693 pt 1): only nodes on a mouth's chain to the open sea,
    // from every mouth up seaParent until a marked node or -1. Inland sea (seaParent -2) collected once too.
    std::vector<uint8_t> marked(N, 0);
    for (const int32_t mouth : p.mouths) {
        for (int32_t cur = mouth; cur >= 0 && p.seaParent[(size_t)cur] >= 0 && !marked[(size_t)cur]; cur = p.seaParent[(size_t)cur]) marked[(size_t)cur] = 1;
    }
    for (int32_t k = 0; k < (int32_t)N; ++k) {
        if (marked[(size_t)k]) p.links.emplace_back(k, p.seaParent[(size_t)k]);
        if (s.sea[(size_t)k] && p.seaParent[(size_t)k] == -2) p.inland.push_back(k);
    }
    return p;
}

struct BasinStats {
    size_t nodes = 0, cut = 0, pockets = 0, moved = 0, skipped = 0; int span = 0; // span: of the widest pocket, m // cut: no way to an outlet; pockets: nodes given a neighbour's label; skipped: stored entries outside the small window
    size_t keptPockets = 0;
    size_t startLabelChanges = 0, unsolvedBigBasins = 0, stampedLast = 0; std::vector<int32_t> joinedBig; // startLabelChanges: land on the level before and now, starting on another label; unsolvedBigBasins: basins over 1 km2 with land nodes at a level but no solved node there; stampedLast: grid nodes stamped sea by the mouth links at the last level; joinedBig: old labels of pockets over 300000 m2 joined to a neighbour
};

// Pockets with no way out join a neighbour (board 11403 item 4): a whole pocket takes the label of the lowest node of
// another basin that touches it (key: skeleton ground, then global index), which no window changes. rim: ways out;
// near(n, fn): fn on every neighbour of n; joined(nodes): for counting. keep(nodes), when set and true, keeps the
// pocket as its own basin instead: no join, no relabel; kept(nodes) is called for it.
template <class Near, class Key, class Joined>
inline void JoinPockets(std::vector<int32_t>& lab, const std::vector<uint8_t>& rim, Near&& near, Key&& keyOf, Joined&& joined,
                        const std::function<bool(const std::vector<int32_t>&)>& keep = {},
                        const std::function<void(const std::vector<int32_t>&)>& kept = {}) {
    const size_t N = lab.size();
    std::vector<uint8_t> ok(N, 0), seen(N);
    std::deque<int32_t> q;
    for (size_t n = 0; n < N; ++n)
        if (lab[n] < 0 || rim[n]) { ok[n] = 1; q.push_back((int32_t)n); }
    auto spread = [&] { // along nodes of the same basin (the sea lets any basin out)
        while (!q.empty()) {
            const int32_t n = q.front(); q.pop_front();
            near(n, [&](int32_t o) { if (!ok[o] && (lab[n] < 0 || lab[o] == lab[n])) { ok[o] = 1; q.push_back(o); } });
        }
    };
    spread();
    std::vector<int32_t> pocket;
    for (bool again = true; again;) {
        again = false;
        std::vector<std::pair<std::vector<int32_t>, int32_t>> join; // decided on the round's start, applied after it
        std::fill(seen.begin(), seen.end(), 0);
        for (size_t first = 0; first < N; ++first) {
            if (ok[first] || seen[first] || lab[first] < 0) continue;
            pocket.assign(1, (int32_t)first); seen[first] = 1;
            std::pair<int64_t, int64_t> best{ INT64_MAX, INT64_MAX }; int32_t to = -1;
            for (size_t m = 0; m < pocket.size(); ++m)
                near(pocket[m], [&](int32_t o) {
                    if (!ok[o] && lab[o] == lab[first]) { if (!seen[o]) { seen[o] = 1; pocket.push_back(o); } return; }
                    if (!ok[o] || lab[o] < 0 || lab[o] == lab[first]) return;
                    const std::pair<int64_t, int64_t> key = keyOf(o);
                    if (key < best) { best = key; to = lab[o]; }
                });
            if (keep && keep(pocket)) { // kept: mark ok and spread as usual, no join or relabel (also with no neighbour to join)
                for (const int32_t n : pocket) { ok[n] = 1; q.push_back(n); }
                if (kept) kept(pocket);
                again = true;
            } else if (to >= 0) join.emplace_back(pocket, to);
        }
        for (const auto& [nodes, to] : join) joined(nodes);
        for (const auto& [nodes, to] : join)
            for (const int32_t n : nodes) { lab[n] = to; ok[n] = 1; q.push_back(n); again = true; }
        spread();
    }
}

// The window of a solve, in skeleton nodes: own (the basins' box) and, with `near`, the whole boxes of every basin within
// 900 m of a node they have (those basins are marked in it), then the margin round all of it.
// The margin is 24 nodes of 200 m round the basin: what labels its nodes (courses, the refinement, pockets) lies within them
// on every world measured (212 km: 0 of 9706 and 9549 basins differ; with 6 or 12 nodes, one did). Not a proof: a window
// counts its rim as a way out, and pockets up to 6.7 km wide were seen.
inline Rect4 SolveWindow(const Parent& p, const std::function<bool(int32_t)>& take, const Rect4& own, const Cure& cure, std::vector<uint8_t>* near = nullptr) {
    const Skeleton& s = *p.s;
    Rect4 all = own;
    if (near) {
        near->assign(p.label.size(), 0);
        const int m = (900 + s.cell - 1) / s.cell;
        for (int j = own.j0; j <= own.j1; ++j)
            for (int i = own.i0; i <= own.i1; ++i) {
                const int32_t l = p.label[(size_t)j * s.W + i];
                if (l < 0 || !take(l)) continue;
                (*near)[l] = 1;
                for (int dj = -m; dj <= m; ++dj)
                    for (int di = -m; di <= m; ++di) {
                        const int x = i + di, y = j + dj;
                        if (x < 0 || y < 0 || x >= s.W || y >= s.D) continue;
                        const int32_t o = p.label[(size_t)y * s.W + x];
                        if (o >= 0) (*near)[o] = 1;
                    }
            }
        for (size_t l = 0; l < near->size(); ++l)
            if ((*near)[l]) { const Rect4& r = p.rect[l]; all = { std::min(all.i0, r.i0), std::min(all.j0, r.j0), std::max(all.i1, r.i1), std::max(all.j1, r.j1) }; }
    }
    const int margin = cure.margin ? cure.margin : 24 * 200 / s.cell; // 4.8 km // the refinement looks band + steps cells further
    return { std::max(0, all.i0 - margin), std::max(0, all.j0 - margin), std::min(s.W - 1, all.i1 + margin), std::min(s.D - 1, all.j1 + margin) };
}

// First-level snapshot: when snapOut is given, SolveBasins fills it with the first
// level's grids after level 0 (only when there is a second level). Phase one's result.
struct LevelSnap {
    bool have = false; int64_t a = 0, b = 0; int W = 0, D = 0, c = 0;
    std::vector<int32_t> h, lab, rcv, fill; std::vector<int64_t> area; std::vector<uint8_t> solved;
};

// (#2516 phase two) One stored first-level node, put over the first level's grids
// after level 0 and before the second level (see the inject parameter of SolveBasins).
struct StoreEntry {
    int64_t area = 0;              // first (area first: 40 bytes total)
    int32_t cx = 0, cy = 0;        // first-level cell, absolute
    int32_t lab = -1;              // basin label
    int32_t h = 0;                 // height after the first level
    int32_t level = 0;             // max(h, fill)
    int32_t rcvCx = -1, rcvCy = -1; // receiver, absolute; -1: none
    uint8_t solved = 0;
};
static_assert(sizeof(StoreEntry) == 40, "StoreEntry must be 40 bytes");

// Solves the basins `take` wants (one of them, or all) inside the rectangle `box` through `levels` and writes their nodes
// into the canvas (of the last level's cell size). labels, when given, receives the label of every canvas node.
//
// DIVIDE REFINEMENT (cure.refine, board 11403), at every level before its solve: the labels start as the level before's
// (the skeleton's for the first). Every node within `band` m of a node of another basin follows steepest descent on this
// level's START ground (the level before resampled, every course laid in; link lengths from the jittered nodes) for at
// most `steps` steps. Reaching a node outside the band, it takes that node's label; ending in a pit, in the sea or out of
// steps, it keeps its own. Nodes on a course keep theirs. So a label depends on ground within band + steps cells only.
// The level before's ground near a basin belongs partly to its neighbours, so for every level but the last the
// NEIGHBOURS THE HALO TOUCHES (any basin within 900 m) are built too, whole. The last level builds the taken basins alone, so
// its window is only their own box (as the level before left their labels) and the margin.
inline BasinStats SolveBasins(const Parent& p, const std::function<bool(int32_t)>& take, const Rect4& box, uint64_t seed, const std::vector<Level>& levels,
                              const Cure& cure, int threads, Canvas& out, std::vector<int32_t>* labels = nullptr,
                              bool open = false, LevelSnap* snapOut = nullptr, const std::vector<const StoreEntry*>* inject = nullptr) { // open: the last level drains anywhere (the baseline for the divides' price); snapOut: first level's grids (phase one); inject: stored first-level nodes put over the first level (phase two)
    const Skeleton& s = *p.s;
    BasinStats st;
    const int64_t worldX = (int64_t)(s.W - 1) * s.cell, worldY = (int64_t)(s.D - 1) * s.cell;
    // the basins built in the levels before the last: those taken, and with refinement their neighbours within 900 m
    std::vector<uint8_t> near;
    const Rect4 win = SolveWindow(p, take, box, cure, cure.refine && !cure.noNear && levels.size() > 1 ? &near : nullptr);
    const int bi0 = win.i0, bj0 = win.j0, bi1 = win.i1, bj1 = win.j1;
    // the skeleton's tree cut to the window, for the courses of the first level
    Tree tree; tree.cell = s.cell; tree.i0 = bi0; tree.j0 = bj0; tree.W = bi1 - bi0 + 1; tree.D = bj1 - bj0 + 1;
    for (int j = bj0; j <= bj1; ++j)
        for (int i = bi0; i <= bi1; ++i) {
            const size_t k = (size_t)j * s.W + i;
            const int32_t r = s.rcv[k];
            const int ri = r < 0 ? -1 : r % s.W, rj = r < 0 ? -1 : r / s.W;
            tree.rcv.push_back(r < 0 || ri < bi0 || ri > bi1 || rj < bj0 || rj > bj1 ? -1 : (rj - bj0) * tree.W + (ri - bi0));
            tree.level.push_back(s.level[k]); tree.area.push_back(s.area[k]);
        }
    const Tree skeleton = tree;          // the labels are stamped from it at every level
    // largest skeleton drainage area of each basin in the window, for the unsolvedBigBasins count
    std::unordered_map<int32_t, int64_t> basinArea;
    for (int j = bj0; j <= bj1; ++j) for (int i = bi0; i <= bi1; ++i) {
        const int32_t l = p.label[(size_t)j * s.W + i];
        if (l >= 0) basinArea[l] = std::max(basinArea[l], s.area[(size_t)j * s.W + i]);
    }
    std::vector<int32_t> prevH, prevLab; // the level before
    std::vector<uint8_t> prevSolved;
    for (size_t ln = 0; ln < levels.size(); ++ln) {
        const Level& L = levels[ln];
        const int c = L.cell;
        const bool last = ln + 1 == levels.size();
        const int pc = ln ? levels[ln - 1].cell : s.cell;
        const int64_t pa = (int64_t)bi0 * s.cell / pc, pb = (int64_t)bj0 * s.cell / pc;
        const int pW = (int)((int64_t)bi1 * s.cell / pc - pa + 1), pD = (int)((int64_t)bj1 * s.cell / pc - pb + 1);
        // this level's window: the first one's, but the last level needs no neighbours. Its own nodes are those the level
        // before left in a taken basin (refinement and pockets move the divide past the box).
        Rect4 here = win;
        if (last && ln && !near.empty() && !cure.whole) {
            Rect4 own = box;
            for (int y = 0; y < pD; ++y)
                for (int x = 0; x < pW; ++x) {
                    const int32_t l = prevLab[(size_t)y * pW + x];
                    if (l < 0 || !take(l)) continue;
                    const int64_t px = (pa + x) * pc, py = (pb + y) * pc;
                    own = { std::min(own.i0, (int)(px / s.cell)), std::min(own.j0, (int)(py / s.cell)),
                            std::max(own.i1, (int)((px + s.cell - 1) / s.cell)), std::max(own.j1, (int)((py + s.cell - 1) / s.cell)) };
                }
            const Rect4 q = SolveWindow(p, take, own, cure);
            here = { std::max(win.i0, q.i0), std::max(win.j0, q.j0), std::min(win.i1, q.i1), std::min(win.j1, q.j1) };
        }
        const int64_t a = (int64_t)here.i0 * s.cell / c, b = (int64_t)here.j0 * s.cell / c;
        const int W = (int)((int64_t)here.i1 * s.cell / c - a + 1), D = (int)((int64_t)here.j1 * s.cell / c - b + 1);
        const size_t N = (size_t)W * D;
        // labels: the nearest skeleton node's, then along the skeleton's courses, so that a basin hangs together
        std::vector<int32_t> lab(N);
        for (int y = 0; y < D; ++y)
            for (int x = 0; x < W; ++x) {
                const int64_t px = (a + x) * c, py = (b + y) * c;
                // Start exactly as the coast-off branch does: prevLab when refining, else the skeleton.
                // Only then, with coast on, the sea/land rules below move the coast off the 100 m grid.
                const int32_t prevL = ln ? prevLab[(size_t)std::clamp<int64_t>(FloorDiv(py + pc / 2, pc) - pb, 0, pD - 1) * pW + std::clamp<int64_t>(FloorDiv(px + pc / 2, pc) - pa, 0, pW - 1)] : -1;
                int32_t l = cure.refine && ln ? prevL : PieceAt(s, p.label, px, py);
                if (cure.coast) {
                    // Sea/land follows the smooth skeleton height z, so the coast is not copied from the
                    // 100 m grid. A sea label on ground above 0 takes the nearest skeleton corner that has
                    // a label; a land label on ground at or below 0 goes to sea only beside a skeleton sea corner.
                    const int64_t z = s.height->spline(px, py);
                    const int64_t ci = FloorDiv(px, s.cell), cj = FloorDiv(py, s.cell);
                    if (l < 0 && z > 0) {
                        int64_t bestD = -1; int32_t best = -1;
                        for (int dj = 0; dj < 2; ++dj) for (int di = 0; di < 2; ++di) {
                            const int64_t i = std::clamp<int64_t>(ci + di, 0, s.W - 1), j = std::clamp<int64_t>(cj + dj, 0, s.D - 1);
                            const int32_t cl = p.label[(size_t)j * s.W + i];
                            if (cl < 0) continue;
                            const int64_t d = std::llabs(i * s.cell - px) + std::llabs(j * s.cell - py);
                            if (bestD < 0 || d < bestD) { bestD = d; best = cl; } // ties keep the lowest index, scanned in index order
                        }
                        if (best >= 0) l = best;
                    } else if (l >= 0 && z <= 0) {
                        bool seaCorner = false;
                        for (int dj = 0; dj < 2 && !seaCorner; ++dj) for (int di = 0; di < 2; ++di) {
                            const int64_t i = std::clamp<int64_t>(ci + di, 0, s.W - 1), j = std::clamp<int64_t>(cj + dj, 0, s.D - 1);
                            seaCorner = s.sea[(size_t)j * s.W + i] != 0;
                        }
                        if (seaCorner) l = -1;
                    }
                    lab[(size_t)y * W + x] = l;
                } else {
                    lab[(size_t)y * W + x] = l;
                }
                // Test a (15597): count AFTER the coast rules — land on the level before and land in the
                // final lab, but a different label. The rules only move sea <-> land, so this stays 0.
                if (ln && prevL >= 0 && l >= 0 && l != prevL) ++st.startLabelChanges;
            }
        if (cure.coast) {
            // The sea/land rules may never close a mouth (15610 pt 5c, 15624 pt 1): stamp each marked link and every
            // mouth's own node as sea, 8-connected straight between the two skeleton nodes, in GLOBAL grid
            // coordinates, writing only nodes inside this window, before the courses write where lab >= 0.
            std::vector<uint8_t> stampedSeen(N, 0);
            auto stamp = [&](int64_t gx, int64_t gy) {
                if (gx < a || gx >= a + W || gy < b || gy >= b + D) return;
                const size_t idx = (size_t)(gy - b) * W + (gx - a);
                lab[idx] = -1;
                if (last && !stampedSeen[idx]) { stampedSeen[idx] = 1; ++st.stampedLast; } // distinct nodes only (15693)
            };
            auto atGrid = [&](int32_t skel, int64_t& gx, int64_t& gy) {
                gx = FloorDiv((skel % s.W) * s.cell + c / 2, c);
                gy = FloorDiv((skel / s.W) * s.cell + c / 2, c);
            };
            for (const auto& [from, to] : p.links) {
                int64_t x0, y0, x1, y1; atGrid(from, x0, y0); atGrid(to, x1, y1);
                if (std::max(x0, x1) < a || std::min(x0, x1) >= a + W || std::max(y0, y1) < b || std::min(y0, y1) >= b + D) continue; // box misses the window
                const int64_t steps = std::max(std::llabs(x1 - x0), std::llabs(y1 - y0));
                for (int64_t t = 0; t <= steps; ++t) // one node wide around the line: prevLab sea spread wider than the line
                    for (int64_t dy = -1; dy <= 1; ++dy) for (int64_t dx = -1; dx <= 1; ++dx)
                        stamp(x0 + (x1 - x0) * t / std::max<int64_t>(steps, 1) + dx, y0 + (y1 - y0) * t / std::max<int64_t>(steps, 1) + dy);
            }
            for (const int32_t mouth : p.mouths) { int64_t gx, gy; atGrid(mouth, gx, gy); stamp(gx, gy); } // every mouth, whatever its parent
            for (const int32_t k : p.inland) { int64_t gx, gy; atGrid(k, gx, gy); stamp(gx, gy); } // inland sea: no link, keep each node sea
        }
        auto nodeAt = [&](int64_t px, int64_t py) -> ptrdiff_t {
            const int64_t x = FloorDiv(px + c / 2, c) - a, y = FloorDiv(py + c / 2, c) - b;
            return x < 0 || y < 0 || x >= W || y >= D ? -1 : (ptrdiff_t)(y * W + x);
        };
        std::vector<uint8_t> onCourse(N, 0);
        Courses(skeleton, c, cure, seed, [&](int64_t px, int64_t py, int32_t, size_t k) {
            const ptrdiff_t n = nodeAt(px, py);
            const int32_t own = p.label[(size_t)(bj0 + (int)(k / skeleton.W)) * s.W + bi0 + k % skeleton.W];
            if (n >= 0 && own >= 0 && lab[n] >= 0) { lab[n] = own; onCourse[n] = 1; }
        });
        // this level's ground at (px, py) from the four nodes of the level before; own: the label, or -2 for the refinement's
        // ground, which takes every built basin's ground
        auto corner = [&](int64_t i, int64_t j, int32_t own) -> int64_t {
            const int64_t x = std::clamp<int64_t>(i - pa, 0, pW - 1), y = std::clamp<int64_t>(j - pb, 0, pD - 1);
            const size_t at = (size_t)y * pW + x;
            auto skel = [&]() -> int64_t { return s.height->sample((pa + x) * pc, (pb + y) * pc); };
            if (cure.refine) { // the same ground whatever the node's own label: no step where the divide moved
                if (!ln) return skel();
                if (prevLab[at] < 0) return std::min<int64_t>(skel(), 0);
                return prevSolved[at] ? (int64_t)prevH[at] : skel();
            }
            if (ln && own >= 0 && prevLab[at] == own) return prevH[at];
            return skel();
        };
        auto ground = [&](int64_t px, int64_t py, int32_t own) -> int64_t {
            const int64_t i = FloorDiv(px, pc), j = FloorDiv(py, pc), rx = px - i * pc, ry = py - j * pc;
            if (!cure.pinch) { // Field::spline over the sixteen nodes of the level before
                const int64_t c3 = (int64_t)pc * pc * pc, sum6 = 6 * c3;
                auto weights = [&](int64_t r, int64_t (&w)[4]) {
                    const int64_t q = pc - r;
                    w[0] = q * q * q; w[1] = 3 * r * r * r - 6 * r * r * pc + 4 * c3; w[3] = r * r * r; w[2] = sum6 - w[0] - w[1] - w[3];
                };
                int64_t wx[4], wy[4]; weights(rx, wx); weights(ry, wy);
                int64_t sum = 0;
                for (int v = 0; v < 4; ++v) {
                    int64_t row = 0;
                    for (int u = 0; u < 4; ++u) row += wx[u] * corner(i + u - 1, j + v - 1, own);
                    sum += wy[v] * FloorDiv(row * 64 + sum6 / 2, sum6);
                }
                return FloorDiv(sum + sum6 * 32, sum6 * 64);
            }
            const int64_t z00 = corner(i, j, own), z10 = corner(i + 1, j, own), z01 = corner(i, j + 1, own), z11 = corner(i + 1, j + 1, own);
            int64_t z = FloorDiv((z00 * (pc - rx) + z10 * rx) * (pc - ry) + (z01 * (pc - rx) + z11 * rx) * ry + (int64_t)pc * pc / 2, (int64_t)pc * pc);
            if (cure.pinch) z -= Pinch(z00, z10, z01, z11, rx, ry, pc);
            return z;
        };
        std::vector<int32_t> g0; // with refinement: this level's ground (no courses), where it was needed
        if (cure.refine) { // board 11403: move the divide by steepest descent on the start ground (see above)
            std::vector<uint8_t> edge(N, 0);
            for (int y = 0; y < D; ++y)
                for (int x = 0; x < W; ++x) {
                    const size_t n = (size_t)y * W + x;
                    if (lab[n] < 0) continue;
                    if (x + 1 < W && lab[n + 1] >= 0 && lab[n + 1] != lab[n]) edge[n] = edge[n + 1] = 1;
                    if (y + 1 < D)
                        for (int dx = -1; dx <= 1; ++dx) {
                            if (x + dx < 0 || x + dx >= W) continue;
                            const size_t o = n + W + dx;
                            if (lab[o] >= 0 && lab[o] != lab[n]) edge[n] = edge[o] = 1;
                        }
                }
            const std::vector<uint8_t> band = Grow(edge, W, D, cure.band / c), reach = Grow(band, W, D, cure.steps + 1);
            g0.assign(N, INT32_MIN);
            ParallelCells(N, threads, [&](size_t n) {
                if (reach[n]) g0[n] = (int32_t)ground((a + (int64_t)(n % W)) * c, (b + (int64_t)(n / W)) * c, -2);
            });
            std::vector<int32_t> course(N, INT32_MAX);
            if (L.burn)
                Courses(tree, c, cure, seed, [&](int64_t px, int64_t py, int32_t level, size_t) {
                    const ptrdiff_t n = nodeAt(px, py);
                    if (n >= 0) course[n] = std::min(course[n], level);
                });
            std::vector<int32_t> moved = lab;
            ParallelCells(N, threads, [&](size_t n) {
                if (!band[n] || lab[n] < 0 || onCourse[n]) return;
                size_t q = n;
                for (int step = 0; step < cure.steps; ++step) {
                    const int x = (int)(q % W), y = (int)(q / W);
                    int64_t qx, qy; NodeSpot(a + x, b + y, c, cure.jitter, seed, qx, qy);
                    const int64_t here = std::min(g0[q], course[q]);
                    int64_t best = 0; ptrdiff_t to = -1;
                    for (int dy = -1; dy <= 1; ++dy)
                        for (int dx = -1; dx <= 1; ++dx) {
                            if ((!dx && !dy) || x + dx < 0 || y + dy < 0 || x + dx >= W || y + dy >= D) continue;
                            const size_t o = q + (ptrdiff_t)dy * W + dx;
                            const int64_t fall = here - std::min(g0[o], course[o]);
                            if (fall <= 0) continue;
                            int64_t ox, oy; NodeSpot(a + x + dx, b + y + dy, c, cure.jitter, seed, ox, oy);
                            const int64_t vx = dx * c + ox - qx, vy = dy * c + oy - qy;
                            const int64_t slope = fall * 4096 / std::max<int64_t>(1, Root40(vx * vx + vy * vy));
                            if (slope > best) { best = slope; to = (ptrdiff_t)o; }
                        }
                    if (to < 0 || lab[to] < 0) break;
                    q = (size_t)to;
                    if (!band[q] || onCourse[q]) { moved[n] = lab[q]; break; }
                }
            });
            for (size_t n = 0; n < N; ++n) st.moved += moved[n] != lab[n];
            lab.swap(moved);
        }
        { // pockets with no way out join a neighbour (board 11403 item 4), see JoinPockets
            std::vector<uint8_t> rim(N, 0);
            for (size_t n = 0; n < N; ++n) {
                const int64_t px = (a + (int64_t)(n % W)) * c, py = (b + (int64_t)(n / W)) * c;
                rim[n] = n % W == 0 || n % W == (size_t)W - 1 || n / W == 0 || n / W == (size_t)D - 1 || px == 0 || py == 0 || px == worldX || py == worldY;
            }
            JoinPockets(lab, rim,
                [&](int32_t n, auto&& fn) {
                    for (int dy = -1; dy <= 1; ++dy)
                        for (int dx = -1; dx <= 1; ++dx) {
                            const int x = n % W + dx, y = n / W + dy;
                            if (x >= 0 && y >= 0 && x < W && y < D) fn((int32_t)((size_t)y * W + x));
                        }
                },
                [&](int32_t o) { return std::pair<int64_t, int64_t>{ s.height->sample((a + o % W) * c, (b + o / W) * c), (b + o / W) * (worldX / c + 1) + a + o % W }; },
                [&](const std::vector<int32_t>& nodes, int32_t) {
                    int x0 = W, x1 = 0, y0 = D, y1 = 0;
                    for (const int32_t n : nodes) { x0 = std::min(x0, n % W); x1 = std::max(x1, n % W); y0 = std::min(y0, n / W); y1 = std::max(y1, n / W); }
                    st.span = std::max(st.span, std::max(x1 - x0, y1 - y0) * c);
                    st.pockets += nodes.size();
                    const int32_t oldL = lab[nodes[0]];
                    if (oldL >= 0 && (int64_t)nodes.size() * c * c > 300000) st.joinedBig.push_back(oldL); // b2 (15624 pt 5): the pocket's own size
                });
        }
        std::vector<uint8_t> type(N, kOutside), coast(N, 0); // coast: beside this basin's sea nodes, whose labels come from the skeleton's sea
        std::vector<int32_t> h(N), up(N), rain(N), sed(N, 0);
        std::vector<int32_t> rock[kColumnFields];
        for (auto& v : rock) v.resize(N);
        auto wanted = [&](size_t n) { return lab[n] >= 0 && (take(lab[n]) || (!last && !near.empty() && near[lab[n]])); };
        for (int y = 0; y < D; ++y)
            for (int x = 0; x < W; ++x) {
                const size_t n = (size_t)y * W + x;
                const int64_t px = (a + x) * c, py = (b + y) * c;
                bool mine = wanted(n), shore = false;
                if (!mine && lab[n] < 0)
                    for (int dj = -1; dj <= 1 && !shore; ++dj)
                        for (int di = -1; di <= 1; ++di)
                            if (x + di >= 0 && y + dj >= 0 && x + di < W && y + dj < D && wanted((size_t)(y + dj) * W + x + di)) { shore = true; break; }
                if (!mine && !shore) continue;
                const bool edge = px == 0 || py == 0 || px == worldX || py == worldY;
                type[n] = shore || edge ? kOutlet : kFree; coast[n] = shore || edge;
                up[n] = s.up->spline(px, py); rain[n] = s.rain->spline(px, py); for (int k = 0; k < kColumnFields; ++k) rock[k][n] = s.rock[k]->spline(px, py);
                const int64_t z = cure.refine && g0[n] != INT32_MIN ? (int64_t)g0[n] : ground(px, py, lab[n]);
                h[n] = (int32_t)(shore ? std::min<int64_t>(z, 0) : z);
            }
        if (L.burn)
            Courses(tree, c, cure, seed, [&](int64_t px, int64_t py, int32_t z, size_t k) {
                const ptrdiff_t n = nodeAt(px, py);
                if (n < 0 || type[n] != kFree) return;
                const int64_t i = tree.i0 + (int64_t)(k % tree.W), j = tree.j0 + (int64_t)(k / tree.W);
                const int32_t own = ln ? prevLab[k] : PieceAt(s, p.label, i * tree.cell, j * tree.cell);
                if (own == lab[n]) h[n] = std::min(h[n], z);
            });
        RiverGrid g; g.W = W; g.D = D; g.cell = c; g.i0 = a; g.j0 = b; g.seed = seed; g.threads = threads;
        g.steps = L.steps; g.cut = L.cut; g.uplift = L.uplift; g.widen = L.widen; g.jitter = cure.jitter; g.rough = cure.rough;
        g.up = up.data(); g.rain = rain.data(); for (int k = 0; k < kColumnFields; ++k) g.rock.f[k] = rock[k].data(); g.h = h.data(); g.sed = sed.data();
        g.type = type.data(); g.coast = coast.data(); g.lab = open && ln + 1 == levels.size() ? nullptr : lab.data();
        if (L.space) { // this level on the mesh (board 11677): the ground onto the grid, then the grid's flood alone
            const bool divides = !(open && last);
            MeshSolve ms;
            const int64_t pad = 3 * (int64_t)L.space;
            ms.m = MakeMesh(a * c - pad, b * c - pad, (a + W - 1) * c + pad, (b + D - 1) * c + pad, L.space, seed, threads);
            ms.steps = L.steps; ms.cut = L.cut; ms.uplift = L.uplift; ms.widen = L.widen; ms.threads = threads;
            ms.Size();
            const size_t P = ms.m.p.size();
            ms.lab.assign(P, -1); ms.coast.assign(P, 0);
            std::vector<uint8_t> rim(P, 0);
            auto at = [&](size_t k, int64_t& px, int64_t& py) { px = std::clamp<int64_t>(ms.m.p[k].x, 0, worldX); py = std::clamp<int64_t>(ms.m.p[k].y, 0, worldY); };
            for (size_t k = 0; k < P; ++k) { // a point takes the label of the grid node nearest to it
                int64_t px, py; at(k, px, py);
                const int64_t x = std::clamp<int64_t>(FloorDiv(px + c / 2, c) - a, 0, W - 1), y = std::clamp<int64_t>(FloorDiv(py + c / 2, c) - b, 0, D - 1);
                ms.lab[k] = lab[(size_t)y * W + x];
                const int px0 = (int)(k % ms.m.W), py0 = (int)(k / ms.m.W);
                rim[k] = px0 == 0 || py0 == 0 || px0 == ms.m.W - 1 || py0 == ms.m.D - 1 || px == 0 || py == 0 || px == worldX || py == worldY;
            }
            if (cure.coast) {
                // Mesh stamp (15624 pt 2): mesh points within L.space / 2 of a marked link are sea, before JoinPockets.
                const int64_t half = L.space / 2;
                for (const auto& [from, to] : p.links) {
                    const int64_t x0 = (from % s.W) * s.cell, y0 = (from / s.W) * s.cell;
                    const int64_t x1 = (to % s.W) * s.cell, y1 = (to / s.W) * s.cell;
                    const int64_t i0 = std::max<int64_t>(ms.m.i0, FloorDiv(std::min(x0, x1) - half, L.space));
                    const int64_t i1 = std::min<int64_t>(ms.m.i0 + ms.m.W - 1, FloorDiv(std::max(x0, x1) + half, L.space));
                    const int64_t j0 = std::max<int64_t>(ms.m.j0, FloorDiv(std::min(y0, y1) - half, L.space));
                    const int64_t j1 = std::min<int64_t>(ms.m.j0 + ms.m.D - 1, FloorDiv(std::max(y0, y1) + half, L.space));
                    if (i1 < i0 || j1 < j0) continue;
                    const int64_t dx = x1 - x0, dy = y1 - y0, len2 = dx * dx + dy * dy;
                    for (int64_t j = j0; j <= j1; ++j) for (int64_t i = i0; i <= i1; ++i) {
                        const size_t k = (size_t)(j - ms.m.j0) * ms.m.W + (i - ms.m.i0);
                        const int64_t vx = ms.m.p[k].x - x0, vy = ms.m.p[k].y - y0;
                        bool near = false;
                        if (len2 == 0) near = vx * vx + vy * vy <= half * half;
                        else if (vx * dx + vy * dy <= 0) near = vx * vx + vy * vy <= half * half;
                        else if (vx * dx + vy * dy >= len2) { const int64_t wx = ms.m.p[k].x - x1, wy = ms.m.p[k].y - y1; near = wx * wx + wy * wy <= half * half; }
                        else { const int64_t cr = vx * dy - vy * dx; near = cr * cr <= half * half * len2; }
                        if (near) ms.lab[k] = -1;
                    }
                }
            }
            std::vector<std::vector<int32_t>> keptPockets; // pockets >= 50000 m2 kept as their own basin, for an outlet below
            JoinPockets(ms.lab, rim,
                [&](int32_t k, auto&& fn) { for (int n = ms.m.first[k]; n < ms.m.first[k + 1]; ++n) fn(ms.m.link[n]); },
                [&](int32_t k) { int64_t px, py; at(k, px, py); return std::pair<int64_t, int64_t>{ s.height->sample(px, py), ms.m.p[k].y * (4 * worldX) + ms.m.p[k].x }; },
                [&](const std::vector<int32_t>& nodes) {
                    st.pockets += nodes.size();
                    const int32_t oldL = ms.lab[nodes[0]]; // still the old label: relabelling comes after this call
                    if (oldL >= 0 && (int64_t)nodes.size() * L.space * L.space > 300000) st.joinedBig.push_back(oldL); // b2: mesh points at their own spacing
                },
                [&](const std::vector<int32_t>& nodes) { return nodes.size() * (int64_t)L.space * L.space >= 50000; },
                [&](const std::vector<int32_t>& nodes) { keptPockets.push_back(nodes); ++st.keptPockets; });
            auto mineAt = [&](int32_t l) { return l >= 0 && (take(l) || (!last && !near.empty() && near[l])); };
            ParallelCells(P, threads, [&](size_t k) {
                bool shore = false;
                if (ms.lab[k] < 0)
                    for (int n = ms.m.first[k]; n < ms.m.first[k + 1] && !shore; ++n) shore = mineAt(ms.lab[ms.m.link[n]]);
                if (!mineAt(ms.lab[k]) && !shore) { ms.type[k] = kOutside; return; }
                int64_t px, py; at(k, px, py);
                const bool edge = px == 0 || py == 0 || px == worldX || py == worldY;
                ms.type[k] = shore || edge ? kOutlet : kFree; ms.coast[k] = shore || edge;
                ms.up[k] = s.up->spline(px, py); ms.rain[k] = s.rain->spline(px, py); for (int f = 0; f < kColumnFields; ++f) ms.rock[f][k] = s.rock[f]->spline(px, py);
                const int64_t z = ground(px, py, cure.refine ? -2 : ms.lab[k]);
                ms.h[k] = (int32_t)(shore ? std::min<int64_t>(z, 0) : z);
            });
            // a sea point beside none of the basins built here still shapes a triangle: its height from the ground too
            for (size_t k = 0; k < P; ++k)
                if (ms.lab[k] < 0 && ms.type[k] == kOutside) { int64_t px, py; at(k, px, py); ms.h[k] = (int32_t)std::min<int64_t>(ground(px, py, cure.refine ? -2 : -1), 0); }
            if (L.burn) // the courses into the nearest point of their own basin
                Courses(tree, c, cure, seed, [&](int64_t px, int64_t py, int32_t z, size_t k) {
                    const int64_t i = tree.i0 + (int64_t)(k % tree.W), j = tree.j0 + (int64_t)(k / tree.W);
                    const int32_t own = ln ? prevLab[k] : PieceAt(s, p.label, i * tree.cell, j * tree.cell);
                    const int64_t ci = FloorDiv(px, L.space) - ms.m.i0, cj = FloorDiv(py, L.space) - ms.m.j0;
                    int64_t best = INT64_MAX; ptrdiff_t to = -1;
                    for (int64_t y = std::max<int64_t>(0, cj - 1); y <= std::min<int64_t>(ms.m.D - 1, cj + 1); ++y)
                        for (int64_t x = std::max<int64_t>(0, ci - 1); x <= std::min<int64_t>(ms.m.W - 1, ci + 1); ++x) {
                            const size_t q = (size_t)y * ms.m.W + x;
                            const int64_t vx = ms.m.p[q].x - px, vy = ms.m.p[q].y - py;
                            if (vx * vx + vy * vy < best) { best = vx * vx + vy * vy; to = (ptrdiff_t)q; }
                        }
                    if (to >= 0 && ms.type[to] == kFree && ms.lab[to] == own) ms.h[to] = std::min(ms.h[to], z);
                });
            for (const auto& pocket : keptPockets) { // a kept pocket's lowest free point becomes its outlet
                int32_t best = -1;
                for (const int32_t k : pocket) {
                    if (ms.type[k] != kFree) continue;
                    if (best < 0 || ms.h[k] < ms.h[best] ||
                        (ms.h[k] == ms.h[best] && ms.m.p[k].y * (4 * worldX) + ms.m.p[k].x < ms.m.p[best].y * (4 * worldX) + ms.m.p[best].x))
                        best = k;
                }
                if (best >= 0) { ms.type[best] = kOutlet; ms.coast[best] = 0; }
            }
            if (!divides) for (size_t k = 0; k < P; ++k) ms.lab[k] = ms.lab[k] < 0 ? -1 : 0;
            SolveMesh(ms);
            std::vector<int32_t> one;
            if (!divides) { one = lab; for (auto& v : one) v = v < 0 ? -1 : 0; }
            MeshOntoGrid(ms, 10, a * c, b * c, c, W, D, divides ? lab.data() : one.data(), type.data(), h.data(), sed.data());
            g.steps = 0;
        }
        SolveRivers(g);
        st.cut += N - (size_t)std::count(type.begin(), type.end(), (uint8_t)kOutside) - g.reached;
        { // a basin over 1 km2 with land nodes here but no node the flood reached (g.rcv >= 0) is left unsolved at this level
            std::unordered_map<int32_t, std::pair<int64_t, int64_t>> byLab; // label -> land nodes, reached nodes
            for (size_t n = 0; n < N; ++n) if (lab[n] >= 0) { auto& e = byLab[lab[n]]; ++e.first; if (g.rcv[n] >= 0) ++e.second; }
            for (const auto& [l, e] : byLab) if (e.first > 0 && e.second == 0 && basinArea[l] > 1000000) ++st.unsolvedBigBasins;
        }
        if (ln + 1 < levels.size()) {
            if (ln == 0 && snapOut) {
                *snapOut = LevelSnap{ true, a, b, W, D, c, h, lab, g.rcv, g.fill, {}, {} };
                snapOut->area.resize(g.area.size());
                for (size_t n = 0; n < g.area.size(); ++n) snapOut->area[n] = g.area[n];
            }
            tree = Tree{ c, W, D, a, b, g.rcv, h, g.area };
            for (size_t n = 0; n < N; ++n) tree.level[n] = type[n] == kOutside ? 0 : std::max(h[n], g.fill[n]);
            prevSolved.assign(N, 0);
            for (size_t n = 0; n < N; ++n) prevSolved[n] = type[n] != kOutside;
            if (ln == 0 && snapOut && snapOut->have) snapOut->solved = prevSolved;
            if (ln == 0 && snapOut) return st; // phase one: first level only, snapshot is the result
            prevH = std::move(h); prevLab = std::move(lab);
            if (ln == 0 && inject) { // phase two: stored strips over the own first level
                for (const StoreEntry* ep : *inject) { const StoreEntry& e = *ep;
                    const int64_t x = (int64_t)e.cx - a, y = (int64_t)e.cy - b;
                    if (x < 0 || y < 0 || x >= W || y >= D) { ++st.skipped; continue; }
                    const size_t n = (size_t)y * W + x;
                    prevH[n] = e.h; prevLab[n] = e.lab; prevSolved[n] = e.solved;
                    const int64_t rx = (int64_t)e.rcvCx - a, ry = (int64_t)e.rcvCy - b;
                    tree.rcv[n] = rx < 0 || ry < 0 || rx >= W || ry >= D ? -1 : (ptrdiff_t)(ry * W + rx);
                    tree.area[n] = e.area; tree.level[n] = e.level;
                }
            }
            continue;
        }
        for (size_t n = 0; n < N; ++n) {
            if (!wanted(n)) continue;
            const int64_t cx = a + (int64_t)(n % W) - out.i0, cy = b + (int64_t)(n / W) - out.j0;
            if (cx < 0 || cy < 0 || cx >= out.W || cy >= out.D) continue;
            const size_t o = (size_t)cy * out.W + cx;
            out.h[o] = h[n];
            out.area[o] = (int32_t)std::min<int64_t>(g.area[n] / 1000, INT32_MAX);
            out.lake[o] = std::max(0, g.fill[n] - h[n]);
            const int32_t r = g.rcv[n];
            out.rcv[o] = r < 0 ? -1 : (int32_t)((b + r / W - out.j0) * out.W + (a + r % W - out.i0));
            if (labels) (*labels)[o] = lab[n];
            ++st.nodes;
        }
    }
    return st;
}

// Known differences from the Rivers100/50/25 chain: MeshOntoGrid lay is fixed 10 in SolveBasins (layers_basins.h:495)
// while Rivers100/50/25 use lay 10/1/1 with keep=1, drop=20, and Level has no keep/drop field; burn is 1 on every
// level (Layer4Levels first has 0); hand-down is SolveBasins ground() instead of frame smooth=5.
inline std::vector<Level> BasinsLevels() {
    if (UseMesh() > 3) return { { 50, 4, 250, 30, 1, 0, 1, 100, 100 }, { 25, 6, 150, 20, 1, 0, 1, 100, 50 }, { 25, 2, 100, 10, 2, 0, 1, 100, 25 } };
    std::vector<Level> levels = Layer4Levels();
    for (Level& l : levels) l.burn = 1;
    return levels;
}

// Inputs: height, lake, load, uplift, rain, then kColumnName[0..6]. Outputs: height, area, lake, sediment, load, down
// (same units as RiversLayer). The skeleton is built from the inputs' own fields, whole world from (0, 0), exactly as
// ReadSkeleton does, so a tile's result does not depend on the tile.
inline void BasinsKernel(const Tile& t) {
    if (t.fields.size() < 5 + (size_t)kColumnFields || t.fields[0]->i0 != 0 || t.fields[0]->j0 != 0) std::abort(); // the skeleton counts places as array index * cell: the world must start at (0, 0)
    const Field* rock[kColumnFields];
    for (int k = 0; k < kColumnFields; ++k) rock[k] = t.fields[5 + k];
    Skeleton s = SkeletonFromFields(*t.fields[0], *t.fields[1], *t.fields[2], *t.fields[3], *t.fields[4], rock, t.seed, t.fields[0]->jitter, 0);
    const Parent p = MakeParent(s);
    // the tile's skeleton nodes, rounded outward on the far side, clamped to the world
    const auto ceilDiv = [](int64_t a, int64_t b) { return -FloorDiv(-a, b); };
    const Rect4 box{ (int)std::clamp<int64_t>(FloorDiv(t.i0 * 25, s.cell), 0, s.W - 1), (int)std::clamp<int64_t>(FloorDiv(t.j0 * 25, s.cell), 0, s.D - 1),
                     (int)std::clamp<int64_t>(ceilDiv((t.i0 + t.w - 1) * 25, s.cell), 0, s.W - 1), (int)std::clamp<int64_t>(ceilDiv((t.j0 + t.h - 1) * 25, s.cell), 0, s.D - 1) };
    Canvas canvas; canvas.W = t.w; canvas.D = t.h; canvas.cell = 25; canvas.i0 = t.i0; canvas.j0 = t.j0;
    const size_t M = (size_t)t.w * t.h;
    canvas.h.assign(M, 0); canvas.area = canvas.lake = canvas.sed = canvas.h; canvas.rcv.assign(M, -1);
    std::vector<int32_t> labels(M, -1);
    Cure cure; cure.refine = 1; cure.coast = 1; cure.jitter = t.set[0]; cure.band = 200; cure.steps = 16;
    SolveBasins(p, [](int32_t) { return true; }, box, t.seed, BasinsLevels(), cure, t.threads, canvas, &labels);
    for (size_t k = 0; k < M; ++k) {
        if (labels[k] >= 0) {
            t.out(0)[k] = canvas.h[k]; t.out(1)[k] = canvas.area[k]; t.out(2)[k] = canvas.lake[k];
            t.out(3)[k] = 0; t.out(4)[k] = 0;
            int32_t down = -1;
            if (canvas.rcv[k] >= 0) { const int dx = canvas.rcv[k] % t.w - (int)(k % (size_t)t.w), dy = canvas.rcv[k] / t.w - (int)(k / (size_t)t.w); down = (dy + 1) * 3 + dx + 1; }
            t.out(5)[k] = down;
        } else {
            const int64_t px = (t.i0 + (int64_t)(k % (size_t)t.w)) * 25, py = (t.j0 + (int64_t)(k / (size_t)t.w)) * 25;
            t.out(0)[k] = std::min(0, s.height->sample(px, py)); // label < 0 is the solver's sea: one authority for the coast (15455)
            t.out(1)[k] = 0; t.out(2)[k] = 0; t.out(3)[k] = 0; t.out(4)[k] = 0; t.out(5)[k] = -1;
        }
    }
}

inline Layer BasinsLayer() {
    Layer l; l.name = "basins25"; l.cell = 25; l.kind = Kind::Solve; l.scope = Scope::Region; l.halo = 1; l.smooth = 0; l.version = 1; l.cpu = BasinsKernel; // halo 1: the frame asks a Region SOLVE for one; the kernel builds the whole skeleton from t.fields and carries nothing in it
    l.in = { "height", "lake", "load", "uplift", "rain" };
    for (const char* n : kColumnName) l.in.push_back(n);
    l.out = { { "height", "mm" }, { "area", "1000 m2" }, { "lake", "mm water" }, { "sediment", "mm sediment" }, { "load", "m3" }, { "down", "neighbour" } };
    l.settings = { { "jitter", 400 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_BASINS_H

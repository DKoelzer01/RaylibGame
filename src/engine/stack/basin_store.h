#ifndef STACK_BASIN_STORE_H
#define STACK_BASIN_STORE_H

// (#2516 phase one) First-level strips, solved once per basin and stored for phase two.
// A basin whose box fits in a T x T tile of skeleton nodes is solved with the other
// basins of the tile (take = all of them, own = union of their boxes, no neighbours,
// 2x margin); a larger basin is solved alone at today's margin. Grouped basins store
// ALL their own first-level nodes; larger basins store only the 900 m strip (nodes
// within 900 m of a node of a different basin). A basin solved with no own-labelled
// node is recorded known-empty (no fallback); a basin never solved is unrecorded
// (phase two falls back to today's window). The level list must be exactly two
// (AfterFirst: the first level stored, the second level reads it).

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <functional>
#include <unordered_map>
#include <map>
#include <mutex>
#include <utility>
#include <vector>

#include "basin_apart.h"

namespace stack {

struct FirstLevelStore {
    std::vector<StoreEntry> entries; // per task basin, in the order tasks were solved
    std::vector<uint8_t> recorded;   // by label: solved (own node seen, or known-empty)
    std::vector<uint8_t> hasOwn;     // by label: at least one own-labelled first-level node
    std::vector<size_t> offsets;     // by label: start in entries (sorted by lab, cy, cx); size = labels + 1
    int64_t bytes() const { return (int64_t)(entries.capacity() * sizeof(StoreEntry)) +
                                   (int64_t)(recorded.size() + hasOwn.size() + offsets.size() * sizeof(size_t)); }
};

inline int64_t PhaseOneBytes(const FirstLevelStore& st) { return st.bytes(); }

// Builds the store. `levels` must be exactly two (AfterFirst); the first level's grids
// are taken through SolveBasins' snapOut. Tasks go through RunWithinBudget with
// BasinTaskCost on each task's actual window.
inline void BuildFirstLevelStore(const Parent& p, uint64_t seed, const std::vector<Level>& levels,
                                 const Cure& cure, int tile, int64_t capBytes, int threads,
                                 FirstLevelStore& store) {
    if (levels.size() != 2) return; // the scheme is first level stored, second level reads it
    const Skeleton& s = *p.s;

    struct Task { std::vector<int32_t> v; Rect4 box; Cure cure; bool grouped; };
    std::map<std::pair<int, int>, Task> tiles;
    std::vector<Task> alone;
    for (size_t n = 0; n < p.rect.size(); ++n) {
        const int32_t l = (int32_t)n;
        const Rect4& r = p.rect[l];
        if (r.i1 < 0) continue;
        if (r.i1 - r.i0 + 1 <= tile && r.j1 - r.j0 + 1 <= tile) {
            Task& t = tiles[{ r.i0 / tile, r.j0 / tile }];
            if (t.v.empty()) {
                t.box = r; t.cure = cure;
                t.cure.margin = (cure.margin ? cure.margin : 24 * 200 / s.cell) * 2;
                t.cure.noNear = 1; t.grouped = true;
            } else {
                t.box = { std::min(t.box.i0, r.i0), std::min(t.box.j0, r.j0), std::max(t.box.i1, r.i1), std::max(t.box.j1, r.j1) };
            }
            t.v.push_back(l);
        } else {
            Task t; t.v = { l }; t.box = r; t.cure = cure; t.cure.noNear = 1; t.grouped = false; alone.push_back(t);
        }
    }
    std::vector<Task> tasks;
    for (auto& [k, t] : tiles) tasks.push_back(t);
    for (auto& t : alone) tasks.push_back(t);

    std::vector<int64_t> cost(tasks.size(), 0);
    for (size_t n = 0; n < tasks.size(); ++n) cost[n] = BasinTaskCost(p, tasks[n].v, tasks[n].box, levels, tasks[n].cure);

    store.recorded.assign(p.label.size(), 0);
    store.hasOwn.assign(p.label.size(), 0);
    std::mutex m;
    std::vector<std::vector<StoreEntry>> parts; // one per task, moved into entries once below
    RunWithinBudget(cost, capBytes, threads, [&](size_t n) {
        const Task& t = tasks[n];
        std::vector<uint8_t> mine(p.label.size(), 0);
        for (const int32_t l : t.v) mine[l] = 1;
        LevelSnap snap;
        Canvas out;
        SolveBasins(p, [&](int32_t l) { return mine[l] != 0; }, t.box, seed, levels, t.cure, 1, out, nullptr, false, &snap);
        if (!snap.have) return;
        // Strip mask (alone tasks only): a node is on the strip if a node with a
        // different label lies within 900 m. Grow the boundary mask (a node with a
        // 4-neighbour of a different label) by the radius: one linear pass.
        std::vector<uint8_t> stripMask;
        if (!t.grouped) {
            const int rr = (900 + snap.c - 1) / snap.c;
            std::vector<uint8_t> bnd(snap.lab.size(), 0);
            for (int y = 0; y < snap.D; ++y) for (int x = 0; x < snap.W; ++x) {
                const int32_t l = snap.lab[(size_t)y * snap.W + x];
                if (x + 1 < snap.W && snap.lab[(size_t)y * snap.W + x + 1] != l) bnd[(size_t)y * snap.W + x] = 1;
                if (y + 1 < snap.D && snap.lab[(size_t)(y + 1) * snap.W + x] != l) bnd[(size_t)y * snap.W + x] = 1;
            }
            stripMask = Grow(bnd, snap.W, snap.D, rr + 1); // +1: strip node is within rr of a different node, within rr+1 of a boundary node
        }
        std::vector<StoreEntry> mine2;
        for (int y = 0; y < snap.D; ++y) for (int x = 0; x < snap.W; ++x) {
            const size_t k = (size_t)y * snap.W + x;
            const int32_t l = snap.lab[k];
            if (l < 0 || !mine[l]) continue;
            if (!t.grouped && !stripMask[k]) continue;
            StoreEntry e; e.area = snap.area[k];
            e.cx = (int32_t)(snap.a + x); e.cy = (int32_t)(snap.b + y); e.lab = l;
            e.h = snap.h[k]; e.level = std::max(snap.h[k], snap.fill[k]);
            e.rcvCx = snap.rcv[k] < 0 ? -1 : (int32_t)(snap.a + snap.rcv[k] % snap.W);
            e.rcvCy = snap.rcv[k] < 0 ? -1 : (int32_t)(snap.b + snap.rcv[k] / snap.W);
            e.solved = snap.solved.empty() ? 0 : snap.solved[k];
            mine2.push_back(e);
        }
        std::lock_guard<std::mutex> lock(m);
        for (const int32_t l : t.v) store.recorded[l] = 1;
        for (const auto& e : mine2) store.hasOwn[e.lab] = 1;
        parts.push_back(std::move(mine2));
    });
    size_t total = 0;
    for (const auto& part : parts) total += part.size();
    store.entries.reserve(total); // exactly once: capacity == size, no growth headroom left uncounted
    for (auto& part : parts) {
        store.entries.insert(store.entries.end(), part.begin(), part.end());
        std::vector<StoreEntry>().swap(part); // free the task's copy after its move into entries
    }
    // Sort once, so the store does not depend on the order threads finished in.
    std::sort(store.entries.begin(), store.entries.end(), [](const StoreEntry& a, const StoreEntry& b) {
        return a.lab != b.lab ? a.lab < b.lab : (a.cy != b.cy ? a.cy < b.cy : a.cx < b.cx);
    });
    store.offsets.assign(p.rect.size() + 1, 0);
    for (const auto& e : store.entries) ++store.offsets[(size_t)e.lab + 1];
    for (size_t l = 1; l < store.offsets.size(); ++l) store.offsets[l] += store.offsets[l - 1];
}

// Phase two: one basin at a time, through RunWithinBudget with the cap reduced by
// the store's bytes. A recorded basin is solved in the small window (noNear, 1x
// margin) with the stored entries of the taken basin and of every basin within
// 900 m of its box put over its first level. An unrecorded basin falls back to
// today's solve (neighbours filled). Counts fallbacks and known-empty basins.
inline size_t SolveBasinsWithStore(const Parent& p, uint64_t seed, const std::vector<Level>& levels,
                                   const Cure& cure, int64_t capBytes, int threads,
                                   const FirstLevelStore& store, Canvas& out,
                                   size_t* fallbacks = nullptr, size_t* knownEmpty = nullptr,
                                   const std::vector<int32_t>* only = nullptr, size_t* outside = nullptr) {
    if (levels.size() != 2) return 0;
    const Skeleton& s = *p.s;
    const int radius = (900 + s.cell - 1) / s.cell;
    // Coarse grid of rects: a label is in every grid cell its rect (expanded by the
    // radius) covers, so neighbours of a basin come from its own cells, not all basins.
    const int gc = 64;
    std::map<std::pair<int, int>, std::vector<int32_t>> grid;
    for (size_t l = 0; l < p.rect.size(); ++l) {
        const Rect4& q = p.rect[l];
        if (q.i1 < 0) continue;
        for (int gy = std::max(0, q.j0 - radius) / gc; gy <= (q.j1 + radius) / gc; ++gy)
            for (int gx = std::max(0, q.i0 - radius) / gc; gx <= (q.i1 + radius) / gc; ++gx)
                grid[{ gx, gy }].push_back((int32_t)l);
    }
    std::vector<int32_t> ids;
    if (only) ids = *only;
    else for (size_t l = 0; l < p.rect.size(); ++l) if (p.rect[l].i1 >= 0) ids.push_back((int32_t)l);
    std::vector<int64_t> cost(ids.size(), 0);
    for (size_t n = 0; n < ids.size(); ++n) {
        Cure cu = cure;
        if (store.recorded[ids[n]]) cu.noNear = 1; // phase two window, not today's
        cost[n] = BasinTaskCost(p, { ids[n] }, p.rect[ids[n]], levels, cu);
    }
    std::atomic<size_t> nodes{ 0 }, fb{ 0 }, ke{ 0 }, sk{ 0 };
    const int64_t budget = capBytes > store.bytes() ? capBytes - store.bytes() : 0;
    RunWithinBudget(cost, budget, threads, [&](size_t n) {
        const int32_t id = ids[n];
        if (!store.recorded[id]) { // never recorded: today's window
            ++fb;
            const BasinStats st = SolveBasins(p, [id](int32_t v) { return v == id; }, p.rect[id], seed, levels, cure, 1, out);
            nodes += st.nodes; sk += st.skipped;
            return;
        }
        if (!store.hasOwn[id]) ++ke;
        const Rect4& r = p.rect[id];
        std::vector<const StoreEntry*> inject;
        thread_local std::vector<int> seenLocal;
        thread_local int stamp = 0;
        if (seenLocal.size() != p.rect.size()) seenLocal.assign(p.rect.size(), 0);
        ++stamp;
        for (int gy = std::max(0, r.j0 - radius) / gc; gy <= (r.j1 + radius) / gc; ++gy)
            for (int gx = std::max(0, r.i0 - radius) / gc; gx <= (r.i1 + radius) / gc; ++gx) {
                const auto it = grid.find({ gx, gy });
                if (it == grid.end()) continue;
                for (const int32_t l : it->second) {
                    if (seenLocal[(size_t)l] == stamp) continue;
                    seenLocal[(size_t)l] = stamp;
                    const Rect4& q = p.rect[l];
                    if (q.i1 < 0 || q.i1 < r.i0 - radius || q.i0 > r.i1 + radius || q.j1 < r.j0 - radius || q.j0 > r.j1 + radius) continue;
                    for (size_t k = store.offsets[(size_t)l]; k < store.offsets[(size_t)l + 1]; ++k) inject.push_back(&store.entries[k]);
                }
            }
        Cure cu = cure; cu.noNear = 1;
        const BasinStats st = SolveBasins(p, [id](int32_t v) { return v == id; }, r, seed, levels, cu, 1, out, nullptr, false, nullptr, &inject);
        nodes += st.nodes; sk += st.skipped;
    });
    if (fallbacks) *fallbacks = fb.load();
    if (knownEmpty) *knownEmpty = ke.load();
    if (outside) *outside = sk.load();
    return nodes.load();
}

// The one entry point the bake will call: same arguments as SolveBasinsApart.
// storeWindow off: SolveBasinsApart unchanged. On: phase one builds the store
// for every basin (neighbours need it), phase two solves only the basins in
// `task`, flattened; the store is freed when this returns. Several basins in
// one task: off solves them together in one box, on solves them one by one.
// storeWindow on but levels not exactly two: SolveBasinsApart, as with the
// switch off, instead of an empty canvas.
inline size_t SolveBasinsEntry(const Parent& p, const std::vector<std::vector<int32_t>>& task, uint64_t seed,
                               const std::vector<Level>& levels, const Cure& cure, int64_t capBytes,
                               int threads, Canvas& out, size_t* fallbacks = nullptr, size_t* knownEmpty = nullptr,
                               int tile = kStoreTileDefault, size_t* outside = nullptr) {
    if (!cure.storeWindow || levels.size() != 2) return SolveBasinsApart(p, task, seed, levels, cure, capBytes, threads, out);
    std::vector<int32_t> only;
    for (const auto& v : task) only.insert(only.end(), v.begin(), v.end());
    FirstLevelStore store;
    BuildFirstLevelStore(p, seed, levels, cure, tile, capBytes, threads, store);
    return SolveBasinsWithStore(p, seed, levels, cure, capBytes, threads, store, out, fallbacks, knownEmpty, &only, outside);
}

} // namespace stack

#endif

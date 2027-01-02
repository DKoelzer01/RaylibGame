#ifndef STACK_BASIN_APART_H
#define STACK_BASIN_APART_H

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

#include "layers_basins.h"

namespace stack {

// Runs work(idx) for every item, strictly largest cost first (ties by index), never letting the
// cost of items running at once exceed cap -- except that an item starts alone when nothing is
// running, so an item over the cap still runs. No smaller item jumps ahead of a larger one that
// is waiting for room. The lock is not held while work runs; the last waiter is always woken
// when a slot frees. Empty input and a single thread are handled (no extra threads are spawned
// for threads <= 1). Cost 0 always fits. The fit test is done by subtraction, so sums near
// INT64_MAX cannot overflow.
inline void RunWithinBudget(const std::vector<int64_t>& cost, int64_t cap, int threads,
                            const std::function<void(size_t)>& work) {
    std::vector<size_t> order(cost.size());
    for (size_t i = 0; i < cost.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return cost[a] != cost[b] ? cost[a] > cost[b] : a < b;
    });
    if (order.empty() || !work) return;
    const int nThreads = threads < 1 ? 1 : threads;

    std::mutex m;
    std::condition_variable cv;
    size_t next = 0;      // next position in order to start
    int running = 0;      // items currently running
    int64_t inUse = 0;    // sum of costs of items currently running

    auto fits = [&](int64_t c) {
        if (running == 0) return true;
        if (cap < inUse) return false; // cap < inUse: nothing fits; also keeps cap - inUse >= 0
        return c <= cap - inUse;       // subtraction: no overflow near INT64_MAX
    };

    auto worker = [&] {
        for (;;) {
            size_t idx;
            int64_t c;
            {
                std::unique_lock<std::mutex> lock(m);
                cv.wait(lock, [&] { return next >= order.size() || fits(cost[order[next]]); });
                if (next >= order.size()) return;
                idx = order[next++];
                c = cost[idx];
                ++running;
                inUse += c; // safe: running was 0, or fits() showed inUse + c <= cap
            }
            work(idx);
            {
                std::lock_guard<std::mutex> lock(m);
                --running;
                inUse -= c;
            }
            cv.notify_all(); // wake every waiter, including the last one
        }
    };

    std::vector<std::thread> team;
    team.reserve(nThreads > 1 ? (size_t)nThreads - 1 : 0);
    for (int t = 1; t < nThreads; ++t) team.emplace_back(worker);
    worker();
    for (auto& t : team) t.join();
}

// Cost of solving a task (a set of basins): 142 bytes times the nodes of its window
// at the finest level's cell c, the window from SolveWindow as SolveBasins takes it for
// its levels before the last: W = bi1 * s.cell / c - bi0 * s.cell / c + 1, the same for D.
// The last level works in a part of it (#6642), so the price is an upper bound. The 142
// bytes a node were measured on seed 1234 (#2516) when the last level used this whole
// window; not measured since. The process itself needs about 1.25e9 more, counted once
// (see the default cap below).
inline int64_t BasinTaskCost(const Parent& p, const std::vector<int32_t>& v, const Rect4& box,
                             const std::vector<Level>& levels, const Cure& cure) {
    if (levels.empty()) return 0;
    std::vector<uint8_t> mine(p.label.size(), 0);
    for (const int32_t l : v) if (l >= 0 && (size_t)l < mine.size()) mine[l] = 1;
    std::vector<uint8_t> near;
    const Rect4 win = SolveWindow(p, [&](int32_t l) { return mine[l] != 0; }, box, cure,
                                  cure.refine && !cure.noNear && levels.size() > 1 ? &near : nullptr);
    const Skeleton& s = *p.s;
    const int c = levels.back().cell;
    const int64_t W = (int64_t)win.i1 * s.cell / c - (int64_t)win.i0 * s.cell / c + 1;
    const int64_t D = (int64_t)win.j1 * s.cell / c - (int64_t)win.j0 * s.cell / c + 1;
    return (int64_t)((__int128)142 * W * D);
}

// Solves each task (a set of basins) apart, one thread per task at a time within the
// budget, largest estimated cost first. Cost of a task: BasinTaskCost. Returns nodes
// summed. The result is the same bits in any order: each task writes only its own
// basins' nodes.
inline size_t SolveBasinsApart(const Parent& p, const std::vector<std::vector<int32_t>>& task, uint64_t seed,
                               const std::vector<Level>& levels, const Cure& cure, int64_t capBytes,
                               int threads, Canvas& out) {
    auto boxOf = [&](const std::vector<int32_t>& v) {
        Rect4 q{ INT32_MAX, INT32_MAX, -1, -1 };
        for (const int32_t l : v) {
            const Rect4& a = p.rect[l];
            q = { std::min(q.i0, a.i0), std::min(q.j0, a.j0), std::max(q.i1, a.i1), std::max(q.j1, a.j1) };
        }
        return q;
    };
    std::vector<int64_t> cost(task.size(), 0);
    for (size_t n = 0; n < task.size(); ++n) cost[n] = BasinTaskCost(p, task[n], boxOf(task[n]), levels, cure);
    std::atomic<size_t> nodes{ 0 };
    RunWithinBudget(cost, capBytes, threads, [&](size_t n) {
        std::vector<uint8_t> mine(p.label.size(), 0);
        for (const int32_t l : task[n]) mine[l] = 1;
        nodes += SolveBasins(p, [&](int32_t l) { return mine[l] != 0; }, boxOf(task[n]), seed, levels, cure, 1, out).nodes;
    });
    return nodes.load();
}

// Default cap: 5700000000 bytes, one thread. Measured on seed 1234 (#2516), before #6642: 142 bytes a
// window node, the process itself about 1.25e9 more; the 338 and 489 km2 basins together
// (5.77e9 by cost) needed 7.39e9 alone and 8.37e9 within a whole run, so the cap keeps
// them apart.
inline size_t SolveBasinsApart(const Parent& p, const std::vector<std::vector<int32_t>>& task, uint64_t seed,
                               const std::vector<Level>& levels, const Cure& cure, Canvas& out) {
    return SolveBasinsApart(p, task, seed, levels, cure, 5700000000LL, 1, out);
}

} // namespace stack

#endif // STACK_BASIN_APART_H

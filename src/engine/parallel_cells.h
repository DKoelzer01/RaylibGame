#ifndef PARALLEL_CELLS_H
#define PARALLEL_CELLS_H

// (#2516 step A1) Per-cell loops of the bake's passes on threads, with the serial loop's exact result.
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <thread>
#include <vector>

// fn(i) for every i in [0, n) on `threads` threads, which take blocks as they get free (the sea costs less than the land).
// fn(i) must write only what belongs to i.
template <class F>
void ParallelCells(size_t n, int threads, F&& fn) {
    const size_t T = (size_t)std::max(1, threads), per = T == 1 ? std::max<size_t>(1, n) : std::max<size_t>(1, n / (T * 32));
    std::atomic<size_t> next{ 0 };
    auto run = [&] { for (size_t b; (b = next.fetch_add(per, std::memory_order_relaxed)) < n;) for (size_t i = b, e = std::min(n, b + per); i < e; ++i) fn(i); };
    std::vector<std::thread> team;
    for (size_t t = 1; t < T; ++t) team.emplace_back(run);
    run();
    for (std::thread& th : team) th.join();
}

#endif // PARALLEL_CELLS_H

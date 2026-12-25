#ifndef PARALLEL_CELLS_H
#define PARALLEL_CELLS_H

// (#2516 step A1) Per-cell loops of the bake's passes on threads, with the serial loop's exact result.
#include <algorithm>
#include <cstddef>
#include <thread>
#include <vector>

// fn(i) for every i in [0, n), in contiguous ranges on `threads` threads. fn(i) must write only what belongs to i.
template <class F>
void ParallelCells(size_t n, int threads, F&& fn) {
    const size_t T = (size_t)std::max(1, threads), per = (n + T - 1) / T;
    auto run = [&](size_t t) { for (size_t i = std::min(n, per * t), e = std::min(n, per * (t + 1)); i < e; ++i) fn(i); };
    std::vector<std::thread> team;
    for (size_t t = 1; t < T; ++t) team.emplace_back(run, t);
    run(0);
    for (std::thread& th : team) th.join();
}

#endif // PARALLEL_CELLS_H

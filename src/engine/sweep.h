#ifndef SWEEP_H
#define SWEEP_H

// (#2516 step A1) Grid loops on threads with the serial loop's exact result, for the bake's passes.
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <thread>
#include <utility>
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

// The in-place loop `for (c = 0; c < n; ++c) body(c);` on threads, when body(c) reads and writes only cell c and the
// cells touched(c, visit) names (its neighbours): every two calls that share a cell run in the serial loop's order, so
// the result is the serial one bit for bit, for any thread count. The cells are cut into lanes of `lane` consecutive
// indices (a grid row) and each lane into segments; a thread takes the next lane and runs its segments in order, each
// waiting for the earlier lanes' segments it shares a cell with. The plan depends only on the neighbours: build it once
// and run it as often as needed.
class OrderedSweep {
public:
    template <class Touched>
    OrderedSweep(size_t n, size_t lane, size_t segment, Touched&& touched)
        : n(n), seg(std::max<size_t>(1, segment)), perLane(std::max<size_t>(1, (std::max<size_t>(1, lane) + seg - 1) / seg)) {
        const size_t width = perLane * seg, lanes = (n + width - 1) / width, segs = lanes * perLane;
        std::vector<int64_t> last(n, -1); // per cell: the latest call (in serial order) that touches it
        start.assign(segs + 1, 0);
        std::vector<std::pair<int, int>> need; // of the segment being built: (lane, its segments that must be done)
        for (size_t s = 0; s < segs; ++s) {
            need.clear();
            const size_t l = s / perLane;
            for (size_t c = std::min(n, s * seg), e = std::min(n, (s + 1) * seg); c < e; ++c) {
                auto visit = [&](size_t z) {
                    const int64_t p = last[z];
                    last[z] = (int64_t)c;
                    if (p < 0) return;
                    const size_t ps = (size_t)p / seg, pl = ps / perLane;
                    if (pl == l) return; // the same lane: already in order
                    const int done = (int)(ps % perLane) + 1;
                    for (auto& w : need) if (w.first == (int)pl) { w.second = std::max(w.second, done); return; }
                    need.push_back({ (int)pl, done });
                };
                visit(c);
                touched(c, visit);
            }
            waits.insert(waits.end(), need.begin(), need.end());
            start[s + 1] = waits.size();
        }
    }

    template <class Body>
    void run(int threads, Body&& body) const {
        const size_t width = perLane * seg, lanes = (n + width - 1) / width;
        if (threads <= 1 || lanes <= 1) { for (size_t c = 0; c < n; ++c) body(c); return; }
        std::vector<std::atomic<int>> done(lanes);
        for (auto& d : done) d.store(0, std::memory_order_relaxed);
        std::atomic<size_t> next{ 0 };
        auto work = [&] {
            for (size_t l; (l = next.fetch_add(1)) < lanes;)
                for (size_t k = 0; k < perLane; ++k) {
                    const size_t s = l * perLane + k;
                    for (size_t w = start[s]; w < start[s + 1]; ++w)
                        for (int spins = 0; done[waits[w].first].load(std::memory_order_acquire) < waits[w].second; ++spins)
                            if (spins > 256) std::this_thread::yield();
                    for (size_t c = std::min(n, s * seg), e = std::min(n, (s + 1) * seg); c < e; ++c) body(c);
                    done[l].store((int)k + 1, std::memory_order_release);
                }
        };
        std::vector<std::thread> team;
        for (int t = 1; t < threads; ++t) team.emplace_back(work);
        work();
        for (std::thread& th : team) th.join();
    }

private:
    size_t n, seg, perLane;
    std::vector<std::pair<int, int>> waits;
    std::vector<size_t> start; // per segment: its waits
};

#endif // SWEEP_H

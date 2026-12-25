#ifndef STREAM_TREES_H
#define STREAM_TREES_H

// (#605, #2516 step A1) The bake's implicit stream power on threads, with exactly the serial pass's bits.
#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <thread>
#include <vector>

// A barrier for the stream pool: spins briefly, then yields.
struct SpinBarrier {
    explicit SpinBarrier(int n) : n(n) {}
    void wait() {
        const int g = gen.load(std::memory_order_acquire);
        if (count.fetch_add(1, std::memory_order_acq_rel) == n - 1) { count.store(0, std::memory_order_relaxed); gen.fetch_add(1, std::memory_order_release); return; }
        for (int spins = 0; gen.load(std::memory_order_acquire) == g; ++spins) if (spins > 64) std::this_thread::yield(); // never sleeps: a sleep is a whole timer tick (up to 15.6 ms), #621
    }
    const int n;
    std::atomic<int> count{ 0 }, gen{ 0 };
};

// The serial pass walks the flood order and reads each receiver's height as it stands: updated this step when the
// receiver came earlier in the order, the step's starting height when later (a back edge; saved before the step). So a
// cell waits only for its receiver, and the cells form drainage trees (rooted where the receiver doesn't change, or on a
// back edge). The trunks (cells draining much: the lower courses of big rivers) run first on the calling thread; every
// subtree left hanging off them is independent of the others, so the threads take them in chunks, each chunk in flood
// order. Every cell computes what the serial pass computes, whichever thread runs it.
class StreamPool {
public:
    explicit StreamPool(int threads) : T(std::max(1, threads)), bar(T) { for (int t = 1; t < T; ++t) workers.emplace_back([this] { loop(); }); }
    ~StreamPool() { { std::lock_guard<std::mutex> l(m); quit = true; ++stepGen; } cv.notify_all(); for (auto& w : workers) w.join(); }

    // order: the cells, receivers first (the flood's). A cell that is its own receiver, or an outlet, is never computed
    // (and may be left out).
    // drain: each cell's drainage area; it only picks the trunks (the speed), never the result. recv and heights must
    // stay where they are until the next plan.
    void plan(const std::vector<int>& order, const std::vector<int>& recv, const std::vector<uint8_t>& outlet, const std::vector<float>& drain, const float* heights) {
        const size_t cells = recv.size();
        receiver = recv.data(); h = heights;
        where.assign(cells, kUnseen); back.assign(cells, 0); rv.resize(cells); backList.clear(); trunk.clear();
        double total = 0.0; // the area all the trees drain
        for (size_t c = 0; c < cells; ++c) {
            const int r = recv[c];
            if (r == (int)c || outlet[c]) { where[c] = kNone; continue; }
            if (recv[r] == r || outlet[r]) total += drain[c];
        }
        const float limit = (float)(total / (kTrunkShare * T));
        // A subtree goes to the chunk of its root's block of cells, so neighbours in cell order stay together.
        const int chunks = kChunksPerThread * T;
        start.assign((size_t)chunks + 1, 0);
        for (int c : order) {
            const int r = recv[c];
            if (where[c] == kNone) continue;
            int up = where[r];
            if (up == kUnseen) { back[c] = 1; backList.push_back(c); up = kNone; } // it reads the saved height: a root
            if (drain[c] > limit && (up == kTrunk || up == kNone)) { where[c] = kTrunk; trunk.push_back(c); continue; }
            where[c] = up >= 0 ? up : (int)((uint64_t)c * (uint64_t)chunks / cells);
            ++start[where[c] + 1];
        }
        for (int i = 0; i < chunks; ++i) start[i + 1] += start[i];
        list.resize(start[chunks]);
        at.assign(start.begin(), start.end() - 1);
        for (int c : order) if (where[c] >= 0) list[at[where[c]]++] = c;
    }

    // f(c, hr) for every planned cell, hr = its receiver's height as the serial pass reads it.
    template <class F> void stream(F& f) {
        fn = [](void* ctx, const int* it, const int* end, const StreamPool& p) { F& g = *(F*)ctx; for (; it != end; ++it) g(*it, p.recvH(*it)); };
        ctx = &f;
        for (int c : backList) rv[c] = h[receiver[c]];
        fn(ctx, trunk.data(), trunk.data() + trunk.size(), *this);
        next.store(0, std::memory_order_relaxed);
        { std::lock_guard<std::mutex> l(m); ++stepGen; } cv.notify_all(); // the workers start (they wait on the condition between steps, not spinning)
        work();
    }

private:
    static constexpr int kChunksPerThread = 16, kTrunkShare = 4, kUnseen = -1, kNone = -2, kTrunk = -3;
    int T;
    SpinBarrier bar;
    std::vector<std::thread> workers;
    bool quit = false;
    std::mutex m; std::condition_variable cv; uint64_t stepGen = 0; // the step start (#621)
    std::atomic<int> next{ 0 };
    const int* receiver = nullptr; const float* h = nullptr;
    std::vector<int> where, at, start, list, trunk, backList;
    std::vector<uint8_t> back;
    std::vector<float> rv;
    void (*fn)(void*, const int*, const int*, const StreamPool&) = nullptr; void* ctx = nullptr;
    float recvH(int c) const { return back[c] ? rv[c] : h[receiver[c]]; }
    void work() {
        for (int i; (i = next.fetch_add(1, std::memory_order_relaxed)) < (int)start.size() - 1;)
            fn(ctx, list.data() + start[i], list.data() + start[i + 1], *this);
        bar.wait(); // the step is done on every thread before the caller moves on (and replans)
    }
    void loop() {
        uint64_t seen = 0;
        for (;;) {
            { std::unique_lock<std::mutex> l(m); cv.wait(l, [&] { return stepGen != seen; }); seen = stepGen; if (quit) return; }
            work();
        }
    }
};

#endif // STREAM_TREES_H

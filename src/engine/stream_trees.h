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
// back edge). The few cells with a large subtree (the trunks: the lower courses of big rivers) run first on the calling
// thread; every subtree left hanging off them is independent of the others, so the threads take them in chunks, each
// chunk in flood order. Every cell computes what the serial pass computes, whichever thread runs it.
class StreamPool {
public:
    explicit StreamPool(int threads) : T(std::max(1, threads)), bar(T) { for (int t = 1; t < T; ++t) workers.emplace_back([this] { loop(); }); }
    ~StreamPool() { { std::lock_guard<std::mutex> l(m); quit = true; ++stepGen; } cv.notify_all(); for (auto& w : workers) w.join(); }

    // order: every receiver-before-donor order of the cells (the flood's). A cell that is its own receiver, or an
    // outlet, is never computed. recv and heights must stay where they are until the next plan.
    void plan(const std::vector<int>& order, const std::vector<int>& recv, const std::vector<uint8_t>& outlet, const float* heights) {
        const size_t cells = recv.size();
        receiver = recv.data(); h = heights;
        std::vector<int>& pos = scratch;
        pos.resize(cells);
        for (size_t k = 0; k < order.size(); ++k) pos[order[k]] = (int)k;
        dep.assign(cells, kNone); back.assign(cells, 0); rv.resize(cells); backList.clear();
        int n = 0;
        for (int c : order) {
            const int r = recv[c];
            if (r == c || outlet[c]) continue;
            ++n;
            if (pos[r] < pos[c]) dep[c] = recv[r] != r && !outlet[r] ? r : kRoot;
            else { dep[c] = kRoot; back[c] = 1; backList.push_back(c); }
        }
        std::vector<int>& size = scratch; // (pos is done with)
        size.assign(cells, 0);
        for (size_t k = order.size(); k-- > 0;) {
            const int c = order[k];
            if (dep[c] == kNone) continue;
            size[c] += 1;
            if (dep[c] >= 0) size[dep[c]] += size[c];
        }
        const int limit = std::max(1, n / (kChunksPerThread * T));
        // Subtree roots into chunks of about `limit` cells, neighbours in cell order together (memory locality).
        chunk.assign(cells, -1);
        int chunks = 0, filled = 0;
        for (size_t c = 0; c < cells; ++c) {
            if (dep[c] == kNone || size[c] > limit || (dep[c] >= 0 && size[dep[c]] <= limit)) continue;
            chunk[c] = chunks;
            if ((filled += size[c]) >= limit) { ++chunks; filled = 0; }
        }
        if (filled > 0) ++chunks;
        start.assign((size_t)chunks + 1, 0); trunk.clear();
        for (int c : order) {
            if (dep[c] == kNone) continue;
            if (size[c] > limit) { trunk.push_back(c); continue; }
            if (chunk[c] < 0) chunk[c] = chunk[dep[c]];
            ++start[chunk[c] + 1];
        }
        for (int i = 0; i < chunks; ++i) start[i + 1] += start[i];
        list.resize(start[chunks]);
        std::vector<int>& at = scratch; // (size is done with once the trunk cells are known: chunk[c] < 0 marks them)
        at.assign(start.begin(), start.end() - 1);
        for (int c : order) if (chunk[c] >= 0) list[at[chunk[c]]++] = c;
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
    static constexpr int kChunksPerThread = 8, kNone = -2, kRoot = -1;
    int T;
    SpinBarrier bar;
    std::vector<std::thread> workers;
    bool quit = false;
    std::mutex m; std::condition_variable cv; uint64_t stepGen = 0; // the step start (#621)
    std::atomic<int> next{ 0 };
    const int* receiver = nullptr; const float* h = nullptr;
    std::vector<int> scratch, dep, chunk, start, list, trunk, backList;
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

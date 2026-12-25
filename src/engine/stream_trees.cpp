#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516) The threaded stream power gives the serial pass's bits at every thread count.
#include <gtest/gtest.h>
#include <cmath>
#include <cstring>
#include <queue>
#include <utility>
#include "stream_trees.h"

TEST(StreamTrees, SameBitsAsSerialAtEveryThreadCount) {
    const int N = 192, cells = N * N;
    auto hash = [](int c, int k) { uint32_t v = (uint32_t)c * 2654435761u ^ (uint32_t)k * 40503u; v ^= v >> 13; v *= 0x5bd1e995u; return v ^ (v >> 15); };
    std::vector<float> h0(cells), hf(cells);
    std::vector<uint8_t> outlet(cells, 0), seen(cells, 0);
    std::vector<int> recv(cells), order;
    for (int c = 0; c < cells; ++c) h0[c] = (float)(c % N) + 0.001f * (float)(hash(c, 0) % 5000u);
    using Item = std::pair<float, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
    for (int c = 0; c < cells; ++c) if (c % N == 0) { outlet[c] = 1; seen[c] = 1; hf[c] = h0[c]; recv[c] = c; pq.push({ h0[c], c }); }
    while (!pq.empty()) { // a priority flood: the parent is the receiver
        const int c = pq.top().second; pq.pop(); order.push_back(c);
        const int nb[4] = { c % N ? c - 1 : -1, c % N < N - 1 ? c + 1 : -1, c - N, c + N < cells ? c + N : -1 };
        for (int o : nb) {
            if (o < 0 || seen[o]) continue;
            seen[o] = 1; recv[o] = c; hf[o] = std::max(h0[o], hf[c] + 1e-3f); pq.push({ hf[o], o });
        }
    }
    std::vector<float> drain(cells, 1.0f);
    for (size_t k = order.size(); k-- > 0;) if (recv[order[k]] != order[k]) drain[recv[order[k]]] += drain[order[k]];
    // Back edges (the receiver later in the order), as the bake can have them: they read the step's starting height.
    for (int k = 1; k + 1 < (int)order.size(); k += 97)
        if (!outlet[order[k]]) recv[order[k]] = order[k + 1];
    auto run = [&](int threads) {
        std::vector<float> h = h0;
        auto cell = [&](int c, float hr) { const float f = 0.1f + 0.001f * (float)(hash(c, 1) % 900u); h[c] = std::max((h[c] + 0.01f + f * hr) / (1.0f + f), hr); };
        if (threads == 0) { // the serial pass
            for (int step = 0; step < 6; ++step) for (int c : order) if (recv[c] != c && !outlet[c]) cell(c, h[recv[c]]);
        } else {
            StreamPool pool(threads);
            for (int step = 0; step < 6; ++step) {
                if (step % 3 == 0) pool.plan(order, recv, outlet, drain, h.data());
                pool.stream(cell);
            }
        }
        return h;
    };
    const std::vector<float> serial = run(0);
    EXPECT_NE(std::memcmp(serial.data(), h0.data(), cells * sizeof(float)), 0);
    for (int threads : { 1, 2, 3, 4, 6, 8, 16 }) {
        const std::vector<float> got = run(threads);
        EXPECT_EQ(std::memcmp(got.data(), serial.data(), cells * sizeof(float)), 0) << threads << " threads";
    }
}
#endif

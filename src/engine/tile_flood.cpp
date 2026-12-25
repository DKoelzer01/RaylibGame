#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516) The flood in tiles on threads gives the serial priority flood's bits at every thread count.
#include <gtest/gtest.h>
#include <cmath>
#include <queue>
#include <utility>
#include "tile_flood.h"

TEST(TileFlood, SameBitsAsSerialAtEveryThreadCount) {
    const int N = 150, cells = 6 * N * N; // 3 x 3 tiles a face, the last ones cut short
    static const int di[8] = { 1, -1, 0, 0, 1, 1, -1, -1 }, dj[8] = { 0, 0, 1, -1, 1, -1, 1, -1 };
    // The bake's cube: across a face edge by direction, so some links near the corners go one way only.
    auto nbOf = [&](size_t c, int k) {
        const int f = (int)c / (N * N), r = (int)c % (N * N), i = r % N + di[k], j = r / N + dj[k];
        if (i >= 0 && j >= 0 && i < N && j < N) return (f * N + j) * N + i;
        const int ax = f >> 1;
        float p[3];
        p[ax] = (f & 1) ? 1.0f : -1.0f; p[(ax + 1) % 3] = -1.0f + (i + 0.5f) * 2.0f / N; p[(ax + 2) % 3] = -1.0f + (j + 0.5f) * 2.0f / N;
        const float x = std::fabs(p[0]), y = std::fabs(p[1]), z = std::fabs(p[2]);
        const int a = x >= y && x >= z ? 0 : y >= z ? 1 : 2;
        const float s = std::fabs(p[a]);
        auto at = [&](float v) { return std::min(N - 1, std::max(0, (int)std::floor((v / s + 1.0f) * 0.5f * N))); };
        const int o = ((a * 2 + (p[a] >= 0.0f)) * N + at(p[(a + 2) % 3])) * N + at(p[(a + 1) % 3]);
        return o == (int)c ? -1 : o;
    };
    auto hash = [](int c, int k) { uint32_t v = (uint32_t)c * 2654435761u ^ (uint32_t)k * 40503u; v ^= v >> 13; v *= 0x5bd1e995u; return v ^ (v >> 15); };
    auto jitter = [&](int c) { return 1e-3f * (1.0f + 4.0f * (float)(hash(c, 2) % 1000u) / 999.0f); };
    // Ground: broad hollows wider than a tile, flats, noise; a sea on part of two faces, a few high outlets.
    std::vector<float> h(cells), own(cells);
    std::vector<uint8_t> outlet(cells, 0);
    for (int c = 0; c < cells; ++c) {
        const int i = c % N, j = c / N % N, f = c / (N * N);
        h[c] = 60.0f + 50.0f * std::sin(0.05f * i + f) * std::cos(0.04f * j) + (hash(i / 9 + j / 9 * 50, f) % 3u ? 0.01f * (hash(c, 0) % 400u) : 0.0f);
        if (f < 2 && i + j < 120) h[c] = -1.0f - 0.01f * (hash(c, 1) % 100u);
        outlet[c] = h[c] <= 0.0f || hash(c, 3) % 40000u == 0;
        own[c] = 1.0f + 0.37f * (hash(c, 4) % 10u);
    }
    // The serial flood, the pop order, and each cell's receiver: where it was reached from, or a random lower cell.
    std::vector<float> hf(cells, 0.0f), area = own;
    std::vector<uint8_t> seen = outlet;
    std::vector<int> from(cells, -1), recv(cells, -1), order, landOrder;
    using Item = std::pair<float, int>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pq;
    for (int c = 0; c < cells; ++c) if (outlet[c]) { hf[c] = h[c]; pq.push({ h[c], c }); }
    while (!pq.empty()) {
        const int c = pq.top().second; pq.pop(); order.push_back(c);
        if (!outlet[c]) landOrder.push_back(c);
        for (int k = 0; k < 8; ++k) {
            const int o = nbOf(c, k);
            if (o < 0 || seen[o]) continue;
            seen[o] = 1; from[o] = c; hf[o] = std::max(h[o], hf[c] + jitter(o)); pq.push({ hf[o], o });
        }
    }
    ASSERT_EQ((int)order.size(), cells);
    int filled = 0;
    for (int c = 0; c < cells; ++c) {
        if (outlet[c]) continue;
        filled += hf[c] > h[c] + 1.0f;
        const int o = nbOf(c, hash(c, 5) % 8u);
        recv[c] = o >= 0 && hf[o] < hf[c] ? o : from[c];
    }
    EXPECT_GT(filled, cells / 20); // real hollows
    for (size_t k = order.size(); k-- > 0;) if (recv[order[k]] >= 0) area[recv[order[k]]] += area[order[k]];

    const TileFlood tiles(N, 6, nbOf);
    ASSERT_TRUE(tiles.ok());
    for (int threads : { 1, 2, 3, 4, 6, 8, 16 }) {
        std::vector<float> got(cells, -5.0f), gotArea(cells, -5.0f);
        std::vector<int> gotOrder;
        tiles.solve(h.data(), outlet.data(), [&](int c) { return h[c]; }, jitter, got.data(), threads);
        tiles.order(got.data(), outlet, threads, gotOrder);
        tiles.drain(recv, own.data(), got.data(), gotArea.data(), threads);
        EXPECT_EQ(std::memcmp(got.data(), hf.data(), cells * sizeof(float)), 0) << threads << " threads";
        EXPECT_EQ(gotOrder, landOrder) << threads << " threads";
        EXPECT_EQ(std::memcmp(gotArea.data(), area.data(), cells * sizeof(float)), 0) << threads << " threads";
        int wrong = 0;
        for (int c = 0; c < cells; ++c) wrong += !outlet[c] && tiles.parent(c, got.data()) != from[c];
        EXPECT_EQ(wrong, 0) << threads << " threads";
    }
}
#endif

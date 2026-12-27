#ifndef STACK_REACHES_H
#define STACK_REACHES_H

// (#2516) The reaches of the moving rivers, from the 25 m rivers' record alone (rivers25: the whole world, whatever area is asked
// for), so that no tile, box or build order can change one. A reach is a river of 20 to 250 km2 from one natural end to the next:
// the 20 or the 250 km2, the sea, a lake, a join with a bigger river. It is never cut elsewhere; a waterfall does not end it.
#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>
#include "frame.h"

namespace stack {

// The river pieces of the 25 m nodes: per node the last node of its piece. A piece ends at a join and at the borders of 1 km squares.
inline std::vector<int32_t> RiverPieces(const Field& A, const Field& dn) {
    const size_t N = A.v.size();
    auto next = [&](int32_t c) -> int32_t {
        const int32_t d = dn.v[c]; if (d < 0) return -1;
        const int x = c % A.w + d % 3 - 1, y = c / A.w + d / 3 - 1;
        return x < 0 || y < 0 || x >= A.w || y >= A.h ? -1 : y * A.w + x;
    };
    auto river = [&](int32_t c) { return A.v[c] >= 1000; };
    auto square = [&](int32_t c) { return std::pair(FloorDiv(A.i0 + c % A.w, 40), FloorDiv(A.j0 + c / A.w, 40)); };
    std::vector<uint8_t> joins(N, 0);
    for (size_t c = 0; c < N; ++c) if (river((int32_t)c)) { const int32_t r = next((int32_t)c); if (r >= 0) ++joins[r]; }
    std::vector<int32_t> piece(N, -1), path;
    for (size_t c = 0; c < N; ++c) {
        int32_t a = (int32_t)c; path.clear();
        while (piece[a] < 0) {
            path.push_back(a);
            const int32_t r = next(a);
            if (r < 0 || (river(a) && (joins[r] > 1 || square(a) != square(r)))) { piece[a] = a; break; }
            a = r;
        }
        const int32_t p = piece[a]; for (int32_t q : path) piece[q] = p;
    }
    return piece;
}

struct Reach {
    static constexpr int32_t kFrom = 20000, kTo = 250000; // 1000 m2
    static constexpr int32_t kLakeNodes = 80; // the lake that ends a reach: 5 ha of 25 m nodes under kLakeDeep and more. A chosen number, not a measured one
    static constexpr int32_t kLakeDeep = 500; // mm: from here on the pass holds a node as standing water
    static constexpr int kLeast = 60;         // nodes: a shorter reach does not move, the stack's own line stays
    std::vector<int32_t> nodes;               // of the record's grid, downstream; with the first sea node where it ends in the sea
    const char *head = "", *tail = "";        // what its two ends are
    int32_t area = 0;                         // 1000 m2 at its lower end
    bool moves() const { return (int)nodes.size() >= kLeast; }
};

// All reaches of the record. Upstream ones come first: a river's area only grows on its way.
inline std::vector<Reach> Reaches(const Field& A, const Field& dn, const Field& L, const Field& H) {
    const int W = A.w, D = A.h; const size_t N = A.v.size();
    auto next = [&](int32_t k) -> int32_t { const int32_t d = dn.v[k]; if (d < 0) return -1; const int x = k % W + d % 3 - 1, y = k / W + d / 3 - 1; return x < 0 || y < 0 || x >= W || y >= D ? -1 : y * W + x; };
    auto sea = [&](int32_t k) { return dn.v[k] < 0 && H.v[k] <= 0; };
    std::vector<int32_t> big(N, -1); // the largest river into a node; of equal ones the lowest direction
    for (int32_t k = 0; k < (int32_t)N; ++k) for (int q = 0; q < 9; ++q) {
        const int u = k % W + q % 3 - 1, v = k / W + q / 3 - 1; if (q == 4 || u < 0 || v < 0 || u >= W || v >= D) continue;
        const int32_t o = v * W + u; if (next(o) == k && (big[k] < 0 || A.v[o] > A.v[big[k]])) big[k] = o;
    }
    std::vector<uint8_t> lake(N, 0), seen(N, 0); std::vector<int32_t> pool;
    auto deep = [&](int32_t k) { return L.v[k] >= Reach::kLakeDeep && !sea(k); };
    for (int32_t s = 0; s < (int32_t)N; ++s) {
        if (seen[s] || !deep(s)) continue;
        pool.assign(1, s); seen[s] = 1;
        for (size_t h = 0; h < pool.size(); ++h) for (int q = 0; q < 9; ++q) {
            const int x = pool[h] % W + q % 3 - 1, y = pool[h] / W + q / 3 - 1; if (x < 0 || y < 0 || x >= W || y >= D) continue;
            const int32_t o = y * W + x; if (!seen[o] && deep(o)) { seen[o] = 1; pool.push_back(o); }
        }
        if ((int)pool.size() >= Reach::kLakeNodes) for (int32_t o : pool) lake[o] = 1;
    }
    auto band = [&](int32_t k) { return A.v[k] >= Reach::kFrom && A.v[k] <= Reach::kTo && !lake[k] && !sea(k); };
    std::vector<Reach> all;
    for (int32_t k = 0; k < (int32_t)N; ++k) {
        if (!band(k) || (big[k] >= 0 && band(big[k]))) continue;
        Reach r; r.nodes.assign(1, k);
        int32_t o; while ((o = next(r.nodes.back())) >= 0 && band(o) && big[o] == r.nodes.back()) r.nodes.push_back(o);
        r.area = A.v[r.nodes.back()];
        r.head = big[k] >= 0 && lake[big[k]] ? "lake" : "20 km2";
        r.tail = o < 0 ? "the world's edge" : sea(o) ? "sea" : lake[o] ? "lake" : big[o] != r.nodes.back() ? "join" : "250 km2";
        all.push_back(std::move(r));
    }
    std::stable_sort(all.begin(), all.end(), [](const Reach& a, const Reach& b) { return a.area < b.area; });
    // A join with a river that moves too: that river changes its place and level, and its unit holds the lowest piece of each
    // side river (FineErosion::parts). So the smaller reach ends where it enters that piece, up to 1 km above the join. This is
    // the only place that says so. The bigger reaches first, so that what is left of them is known.
    const std::vector<int32_t> piece = RiverPieces(A, dn); std::vector<uint8_t> moving(N, 0);
    for (size_t q = all.size(); q-- > 0;) {
        Reach& r = all[q]; const int32_t o = next(r.nodes.back());
        if (o >= 0 && sea(o)) r.nodes.push_back(o);
        else if (o >= 0 && moving[o]) { const int32_t p = piece[r.nodes.back()]; while (!r.nodes.empty() && piece[r.nodes.back()] == p) r.nodes.pop_back(); }
        if (r.moves()) for (int32_t k : r.nodes) if (!sea(k)) moving[k] = 1;
    }
    return all;
}

} // namespace stack

#endif // STACK_REACHES_H

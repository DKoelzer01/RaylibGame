#ifndef TILE_FLOOD_H
#define TILE_FLOOD_H

// (#2516 step A1) The bake's priority flood on threads, with exactly the serial flood's bits.
//
// The serial flood pops cells by (height, cell) and gives each cell its filled height the first time a popped cell
// reaches it. The jitter depends on the reached cell alone and is above zero, so the filled heights are the one solution
// of   hf[o] = max(h[o], min over the cells c that reach o of hf[c] + jitter(o)),   whatever order finds it. So square
// tiles are solved on their own, each from what its neighbours hold so far, until none changes; the values only sink
// towards that solution. The rest follows from hf: the pop order is the cells sorted by (hf, cell), and the cell that
// reached o first is the lowest of those that reach it (Parent).
// A flood that changes heights as it pops (the breach routing) is not of this kind.
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <thread>
#include <vector>
#include "parallel_cells.h"
#include "stream_trees.h" // SpinBarrier

class TileFlood {
public:
    // `faces` grids of side x side cells, numbered face by face, row by row. nbOf(c, k): the k-th of the 8 cells c
    // reaches, -1 for none: inside a face the plain neighbours; it is only asked at the faces' edges, where a link may
    // go one way only (the cube's corners).
    template <class Nb> TileFlood(int side, int faces, Nb&& nbOf) : n(side), F(faces), tn((side + kTile - 1) / kTile) {
        struct Link { int from, to; };
        std::vector<Link> links;
        for (int f = 0; f < F; ++f)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; i += (j == 0 || j == n - 1 || n == 1) ? 1 : n - 1)
                    for (int k = 0; k < 8; ++k) {
                        if (inFace(i + kDi[k], j + kDj[k])) continue;
                        const int c = cell(f, i, j), o = nbOf((size_t)c, k);
                        if (o < 0) continue;
                        if (rimIndex(o) < 0) good = false; // a link into a face's inside: not this scheme's grid
                        links.push_back({ c, o });
                    }
        if (!good) return;
        auto index = [&](std::vector<int>& start, std::vector<int>& list, bool byFrom) {
            start.assign((size_t)F * 4 * n + 1, 0);
            list.resize(links.size());
            for (const Link& l : links) ++start[rimIndex(byFrom ? l.from : l.to) + 1];
            for (size_t i = 1; i < start.size(); ++i) start[i] += start[i - 1];
            std::vector<int> at(start.begin(), start.end() - 1);
            for (const Link& l : links) list[at[rimIndex(byFrom ? l.from : l.to)]++] = byFrom ? l.to : l.from;
        };
        index(outStart, outTo, true);
        index(inStart, inFrom, false);
    }
    bool ok() const { return good; } // false: use the serial flood

    // The order of the serial flood's pops: by height, then by cell (as erosion.cpp's RadixHeap).
    static uint64_t Key(float h, int c) {
        uint32_t b; std::memcpy(&b, &h, 4);
        b = (b & 0x80000000u) ? ~b : (b | 0x80000000u);
        return ((uint64_t)b << 32) | (uint32_t)c;
    }

    // hf: the filled heights over the ground h. fixed cells (outlets) stand at level(c); at least one is needed.
    // jitter(c): what a cell stands above the cell it is filled from, in (0, kMaxJitter).
    template <class Level, class Jitter>
    void solve(const float* h, const uint8_t* fixed, Level&& level, Jitter&& jitter, float* hf, int threads) const {
        const int tiles = F * tn * tn, T = std::max(1, threads);
        std::vector<std::atomic<uint8_t>> dirty(tiles);
        std::vector<int> list;
        std::vector<uint8_t> first(tiles, 1);
        std::atomic<int> next{ 0 };
        SpinBarrier bar(T);
        auto work = [&](int t) {
            Scratch s;
            for (int k; (k = next.fetch_add(1, std::memory_order_relaxed)) < tiles;) { // the start: no cell but the fixed ones is reached
                const Tile a = tile(k);
                bool open = false;
                for (int j = a.j0; j < a.j1; ++j)
                    for (int i = a.i0; i < a.i1; ++i) {
                        const int c = cell(a.f, i, j);
                        if (fixed[c]) hf[c] = level(c); else { hf[c] = kInf; open = true; }
                    }
                dirty[k].store(open, std::memory_order_relaxed); // all fixed (the open sea): nothing to do, ever
                first[k] = open;
            }
            for (;;) {
                bar.wait();
                if (t == 0) {
                    list.clear();
                    for (int k = 0; k < tiles; ++k) if (dirty[k].load(std::memory_order_relaxed)) list.push_back(k);
                    next.store(0, std::memory_order_relaxed);
                }
                bar.wait();
                if (list.empty()) return;
                for (int k; (k = next.fetch_add(1, std::memory_order_relaxed)) < (int)list.size();) {
                    const int id = list[k];
                    dirty[id].exchange(0, std::memory_order_acquire); // before the reads: a later change marks it again
                    solveTile(id, first[id] != 0, h, fixed, jitter, hf, dirty, s);
                    first[id] = 0;
                }
            }
        };
        std::vector<std::thread> team;
        for (int t = 1; t < T; ++t) team.emplace_back(work, t);
        work(0);
        for (std::thread& th : team) th.join();
    }

    // The cell the serial flood reaches c from: the first popped of those that reach it.
    int parent(int c, const float* hf) const {
        uint64_t best = ~0ull; int p = -1;
        forEachIn(c, [&](int o) { const uint64_t k = Key(hf[o], o); if (k < best) { best = k; p = o; } });
        return p;
    }

    // The cells in the serial flood's pop order, without those of `skip`.
    void order(const float* hf, const std::vector<uint8_t>& skip, int threads, std::vector<int>& out) const {
        const size_t cells = (size_t)F * n * n;
        const int T = std::max(1, threads);
        auto range = [T](size_t count, size_t t) { return count * t / T; };
        std::vector<size_t> at((size_t)T + 1, 0);
        ParallelCells(T, T, [&](size_t t) { size_t k = 0; for (size_t c = range(cells, t), e = range(cells, t + 1); c < e; ++c) k += !skip[c]; at[t + 1] = k; });
        for (int t = 0; t < T; ++t) at[t + 1] += at[t];
        const size_t count = at[T];
        std::vector<uint64_t> a(count), b(count);
        ParallelCells(T, T, [&](size_t t) { size_t k = at[t]; for (size_t c = range(cells, t), e = range(cells, t + 1); c < e; ++c) if (!skip[c]) a[k++] = Key(hf[c], (int)c); });
        // By the height's 32 bits, 11 at a time, each pass keeping the order of equals: the cells start in cell order.
        constexpr int kBits = 11, kBins = 1 << kBits;
        std::vector<size_t> pos((size_t)T * kBins);
        for (int shift = 32; shift < 64; shift += kBits) {
            std::fill(pos.begin(), pos.end(), 0);
            ParallelCells(T, T, [&](size_t t) { std::vector<size_t> own(kBins, 0); for (size_t k = range(count, t), e = range(count, t + 1); k < e; ++k) ++own[(a[k] >> shift) & (kBins - 1)]; std::copy(own.begin(), own.end(), pos.begin() + t * kBins); });
            size_t sum = 0;
            for (int d = 0; d < kBins; ++d) for (int t = 0; t < T; ++t) { size_t& p = pos[(size_t)t * kBins + d]; const size_t m = p; p = sum; sum += m; }
            ParallelCells(T, T, [&](size_t t) { size_t* p = &pos[t * kBins]; for (size_t k = range(count, t), e = range(count, t + 1); k < e; ++k) b[p[(a[k] >> shift) & (kBins - 1)]++] = a[k]; });
            a.swap(b);
        }
        out.resize(count);
        ParallelCells(count, T, [&](size_t k) { out[k] = (int)(uint32_t)a[k]; });
    }

    // The drainage areas: own[c] and all that drains into c. The serial pass adds each cell to its receiver in reverse
    // pop order; float sums depend on the order, so here a cell takes its donors in that order too, once all are done.
    // recv[c]: a cell c reaches or is reached from, earlier in the pop order; c itself or -1: none.
    void drain(const std::vector<int>& recv, const float* own, const float* hf, float* area, int threads) const {
        const size_t cells = recv.size();
        std::vector<uint8_t> count(cells, 0); // low half: the donors; high half: those done
        ParallelCells(cells, threads, [&](size_t c) { const int r = recv[c]; if (r >= 0 && r != (int)c) __atomic_fetch_add(&count[r], (uint8_t)1, __ATOMIC_RELAXED); });
        ParallelCells(cells, threads, [&](size_t start) {
            if (__atomic_load_n(&count[start], __ATOMIC_RELAXED) & 15) return; // not a source
            area[start] = own[start];
            for (int c = (int)start;;) { // downstream while this thread brings the last donor
                const int r = recv[c];
                if (r < 0 || r == c) return;
                const uint8_t was = __atomic_fetch_add(&count[r], (uint8_t)16, __ATOMIC_ACQ_REL);
                if ((was >> 4) + 1 != (was & 15)) return;
                uint64_t donors[24]; int m = 0;
                auto donor = [&](int o) {
                    if (recv[o] != r || o == r) return;
                    const uint64_t k = Key(hf[o], o);
                    int at = m;
                    for (int q = 0; q < m; ++q) if (donors[q] == k) return; // both ways round an edge: once
                    for (; at > 0 && donors[at - 1] < k; --at) donors[at] = donors[at - 1];
                    donors[at] = k; ++m;
                };
                forEachIn(r, donor);
                if (const int e = rimIndex(r); e >= 0) for (int q = outStart[e]; q < outStart[e + 1]; ++q) donor(outTo[q]);
                float sum = own[r];
                for (int q = 0; q < m; ++q) sum += area[(uint32_t)donors[q]];
                area[r] = sum;
                c = r;
            }
        });
    }

private:
    static constexpr int kTile = 64, kW = kTile + 2; // a tile and, in its working copy, a border no flood enters
    static constexpr float kInf = std::numeric_limits<float>::infinity(), kMaxJitter = 6e-3f;
    static constexpr int kDi[8] = { 1, -1, 0, 0, 1, 1, -1, -1 }, kDj[8] = { 0, 0, 1, -1, 1, -1, 1, -1 };
    int n, F, tn;
    bool good = true;
    std::vector<int> outStart, outTo, inStart, inFrom; // the links across face edges, by the edge cell they leave / reach

    struct Tile { int f, i0, j0, i1, j1; };
    struct Scratch { float h[kW * kW], f[kW * kW]; std::vector<int> open; std::vector<uint64_t> heap; std::vector<std::pair<int, float>> seeds; };
    int cell(int f, int i, int j) const { return (f * n + j) * n + i; }
    bool inFace(int i, int j) const { return i >= 0 && j >= 0 && i < n && j < n; }
    Tile tile(int t) const {
        const int f = t / (tn * tn), r = t % (tn * tn), i0 = r % tn * kTile, j0 = r / tn * kTile;
        return { f, i0, j0, std::min(n, i0 + kTile), std::min(n, j0 + kTile) };
    }
    int tileOf(int c) const { const int f = c / (n * n), r = c % (n * n); return (f * tn + r / n / kTile) * tn + r % n / kTile; }
    int rimIndex(int f, int i, int j) const { // a place in the edge lists, -1 inside a face
        const int side = j == 0 ? 0 : j == n - 1 ? 1 : i == 0 ? 2 : i == n - 1 ? 3 : -1;
        return side < 0 ? -1 : (f * 4 + side) * n + (side < 2 ? i : j);
    }
    int rimIndex(int c) const { const int r = c % (n * n); return rimIndex(c / (n * n), r % n, r / n); }
    template <class Fn> void forEachIn(int c, Fn&& fn) const { // the cells that reach c
        const int f = c / (n * n), r = c % (n * n), i = r % n, j = r / n, e = rimIndex(f, i, j);
        for (int k = 0; k < 8; ++k) if (e < 0 || inFace(i + kDi[k], j + kDj[k])) fn(c + kDj[k] * n + kDi[k]);
        if (e >= 0) for (int q = inStart[e]; q < inStart[e + 1]; ++q) fn(inFrom[q]);
    }
    // Only a tile's own thread writes its cells; the neighbours' threads may read them meanwhile.
    static float Load(const float* p) { float v; __atomic_load(p, &v, __ATOMIC_RELAXED); return v; }
    static void Store(float* p, float v) { __atomic_store(p, &v, __ATOMIC_RELAXED); }

    template <class Jitter>
    void solveTile(int id, bool isFirst, const float* h, const uint8_t* fixed, Jitter& jitter, float* hf, std::vector<std::atomic<uint8_t>>& dirty, Scratch& s) const {
        const Tile a = tile(id);
        const int w = a.i1 - a.i0, d = a.j1 - a.j0;
        // What the cells around the tile bring to its border.
        s.seeds.clear();
        for (int j = a.j0; j < a.j1; ++j)
            for (int i = a.i0; i < a.i1; i += (j == a.j0 || j == a.j1 - 1 || w == 1) ? 1 : w - 1) {
                const int c = cell(a.f, i, j);
                if (fixed[c] || hf[c] <= h[c]) continue; // on the ground: it can't sink further
                float low = kInf;
                for (int k = 0; k < 8; ++k) {
                    const int ii = i + kDi[k], jj = j + kDj[k];
                    if ((ii >= a.i0 && ii < a.i1 && jj >= a.j0 && jj < a.j1) || !inFace(ii, jj)) continue;
                    low = std::min(low, Load(&hf[cell(a.f, ii, jj)]));
                }
                if (const int e = rimIndex(a.f, i, j); e >= 0) for (int q = inStart[e]; q < inStart[e + 1]; ++q) low = std::min(low, Load(&hf[inFrom[q]]));
                if (low >= hf[c]) continue;
                const float v = std::max(h[c], low + jitter(c));
                if (v < hf[c]) s.seeds.push_back({ (j - a.j0 + 1) * kW + i - a.i0 + 1, v });
            }
        if (s.seeds.empty() && !isFirst) return;
        // A working copy. Fixed cells get an infinite ground: nothing is lower than they stand.
        std::fill(s.f, s.f + kW * kW, -kInf);
        s.open.clear(); s.heap.clear();
        for (int j = 0; j < d; ++j)
            for (int i = 0; i < w; ++i) {
                const int c = cell(a.f, a.i0 + i, a.j0 + j), l = (j + 1) * kW + i + 1;
                s.h[l] = fixed[c] ? kInf : h[c]; s.f[l] = hf[c];
                if (isFirst && fixed[c]) s.open.push_back(l);
            }
        // A cell reached at its own ground is final: its neighbours can be reached from it at once, in any order. The
        // filled ones wait in a heap, so that a hollow fills from its lowest rim.
        auto reach = [&](int l, float v) {
            s.f[l] = v;
            if (v == s.h[l]) s.open.push_back(l);
            else { s.heap.push_back(Key(v, l)); std::push_heap(s.heap.begin(), s.heap.end(), std::greater<uint64_t>()); }
        };
        for (const auto& [l, v] : s.seeds) reach(l, v);
        const int base = cell(a.f, a.i0, a.j0);
        for (;;) {
            int l;
            if (!s.open.empty()) { l = s.open.back(); s.open.pop_back(); }
            else if (!s.heap.empty()) {
                std::pop_heap(s.heap.begin(), s.heap.end(), std::greater<uint64_t>());
                const uint64_t k = s.heap.back(); s.heap.pop_back();
                l = (int)(uint32_t)k;
                if (Key(s.f[l], l) != k) continue; // reached lower since
            } else break;
            const float from = s.f[l];
            for (int k = 0; k < 8; ++k) {
                const int o = l + kDj[k] * kW + kDi[k];
                if (s.f[o] <= from) continue; // (the border round the copy too)
                const float ground = s.h[o];
                if (s.f[o] <= ground) continue;
                float v = ground;
                if (ground < from + kMaxJitter) v = std::max(ground, from + jitter(base + (o / kW - 1) * n + o % kW - 1));
                if (v < s.f[o]) reach(o, v);
            }
        }
        // Back, and the tiles that a changed border cell reaches are looked at again.
        bool side[3][3] = {};
        for (int j = 0; j < d; ++j)
            for (int i = 0; i < w; ++i) {
                const int c = cell(a.f, a.i0 + i, a.j0 + j);
                const float v = s.f[(j + 1) * kW + i + 1];
                if (!(v < hf[c])) continue;
                Store(&hf[c], v);
                if (i > 0 && j > 0 && i < w - 1 && j < d - 1) continue;
                for (int k = 0; k < 8; ++k) { const int x = i + kDi[k], y = j + kDj[k]; side[y < 0 ? 0 : y >= d ? 2 : 1][x < 0 ? 0 : x >= w ? 2 : 1] = true; }
                if (const int e = rimIndex(a.f, a.i0 + i, a.j0 + j); e >= 0)
                    for (int q = outStart[e]; q < outStart[e + 1]; ++q) mark(tileOf(outTo[q]), dirty);
            }
        const int ti = a.i0 / kTile, tj = a.j0 / kTile;
        for (int y = 0; y < 3; ++y)
            for (int x = 0; x < 3; ++x)
                if (side[y][x] && (x != 1 || y != 1) && ti + x - 1 >= 0 && ti + x - 1 < tn && tj + y - 1 >= 0 && tj + y - 1 < tn)
                    mark((a.f * tn + tj + y - 1) * tn + ti + x - 1, dirty);
    }
    static void mark(int t, std::vector<std::atomic<uint8_t>>& dirty) { dirty[t].store(1, std::memory_order_release); }
};

#endif // TILE_FLOOD_H

#ifndef STACK_LAYER_H
#define STACK_LAYER_H

// (#2516 new stack, S1) What a terrain layer is, and all it sees. A layer is named inputs, named outputs, one cell size, a
// halo, integer settings, a version and one kernel. It knows no other layer, thread, tile order or file; the frame
// (frame.h) does those. Offline tool only: nothing here is used by the game.
//
// Same bits everywhere: every field is int32 fixed point, and a kernel uses no float. A node's value may depend on the
// inputs, its global index and the seed only. Ties are broken by global index. Local iterations are Jacobi with
// halo >= reach x steps; anything in place or wider than a halo is a SOLVE layer.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>
#include "parallel_cells.h"

namespace stack {

struct Field; // frame.h

// The kernel's view of one tile (TILES) or of the whole domain (SOLVE; halo 0 if of World scope).
struct Tile {
    int64_t i0 = 0, j0 = 0;       // global index of the first core node; node (i, j) lies at (i * cell, j * cell) m
    int w = 0, h = 0, halo = 0;   // core size, and the ring round it that the inputs also hold
    int cell = 1;                 // m
    int64_t x0 = 0, y0 = 0, x1 = 0, y1 = 0; // m: the world; inputs beyond it repeat its edge
    int stride = 0;               // of the inputs: w + 2 * halo
    uint64_t seed = 0;
    int threads = 1;              // for par(); 1 in a TILES layer
    const int32_t* set = nullptr; // the layer's settings, in declared order
    std::vector<const int32_t*> inputs; // [k][(y + halo) * stride + x + halo], x in [-halo, w + halo)
    std::vector<const Field*> fields;   // the inputs' own fields, uncut and not resampled (RunLayer sets this)
    std::vector<int32_t*> outputs;      // [k][y * w + x], core only

    const int32_t* in(size_t k) const { return inputs[k] + (size_t)halo * stride + halo; } // in(k)[y * stride + x]
    int32_t* out(size_t k) const { return outputs[k]; }
    template <class F> void par(size_t n, F&& fn) const { ParallelCells(n, threads, fn); }
};

enum class Kind { Tiles, Solve };   // square tiles in any order | one solve over the whole domain. A SOLVE of Region scope gets its
                                    // halo too, and must see to it itself that the area asked for changes nothing (fine_erosion.h)
enum class Scope { World, Region }; // built for the whole world (the skeleton) | only where something above needs it

struct Setting { const char* name; int32_t value; };
struct Out { std::string name; const char* unit; }; // the unit names the fixed-point step, e.g. "mm"

struct Layer {
    std::string name;   // one per entry of the list; the same kernel may stand twice under two names
    int version = 1;    // bump with every change of the kernel's result
    int cell = 100;     // m
    int halo = 0;       // nodes of this layer
    Kind kind = Kind::Tiles;
    Scope scope = Scope::Region;
    std::vector<std::string> in; // field names; the newest earlier writer of a name supplies it
    std::vector<Out> out;
    std::vector<Setting> settings;
    void (*cpu)(const Tile&) = nullptr;
    const char* gpu = nullptr;   // later: a compute shader over the same buffers, used only when its hashes equal the CPU's
    bool on = true;
    int pinch = 0;      // 1: the "height" input is resampled without the diagonal saddles (Pinch)
    // 2 (default, board 11546): every input from a coarser parent through a cubic B-spline, so no level shows its parent's
    // squares. 1: the "height" input only. 3: "height" at every level. 0: bilinear. 4: "height" by Catmull-Rom, which passes
    // through the parent's nodes (the fine layers: a B-spline would rub their parent's gullies out).
    // 5: "height" by Catmull-Rom held between the parent's nodes, the rest by the B-spline: a B-spline takes about half the
    // fall beside a crest at every hand-down (board 12294).
    int smooth = 2;
    std::vector<std::string> nearest; // inputs from a coarser parent read at its nearest node (codes such as "down")
    int nodes = 0;      // 1: an input from a parent with jittered nodes is read between its nodes where they are (board 11468)
};

// ---------------------------------------------------------------------------------------- integer maths for kernels
inline int64_t FloorDiv(int64_t a, int64_t b) { const int64_t q = a / b; return q - ((a % b != 0) && ((a < 0) != (b < 0))); }
inline uint32_t Hash32(uint64_t x) {
    x += 0x9e3779b97f4a7c15ull; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull; x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return (uint32_t)((x ^ (x >> 31)) >> 32);
}
inline uint64_t Isqrt(uint64_t v) { // floor of the root: Newton from a power of two above it
    if (v < 2) return v;
    uint64_t r = 1ull << ((65 - __builtin_clzll(v)) / 2), n = (r + v / r) >> 1;
    while (n < r) { r = n; n = (r + v / r) >> 1; }
    return r;
}
// The same floor of the root for v < 2^40, several times faster: a float guess, corrected in integers.
inline int64_t Root40(int64_t v) {
    int64_t r = (int64_t)__builtin_sqrtf((float)v);
    while (r * r > v) --r;
    while ((r + 1) * (r + 1) <= v) ++r;
    return r;
}
// A priority queue for keys that never fall below the last one taken (a flood): 33 buckets by the highest bit that differs.
struct RadixQueue {
    std::vector<std::pair<uint32_t, int32_t>> b[33];
    uint32_t last = 0; size_t size = 0;
    mutable uint32_t low = 0; mutable bool known = false; // the lowest key while b[0] is empty
    static uint32_t Key(int32_t v) { return (uint32_t)v ^ 0x80000000u; } // signed order as unsigned
    static int At(uint32_t x) { return x ? 32 - __builtin_clz(x) : 0; }
    bool empty() const { return !size; }
    void push(int32_t v, int32_t item) { const uint32_t k = Key(v); b[At(k ^ last)].push_back({ k, item }); ++size; if (known) low = std::min(low, k); }
    // The lowest value; only when not empty. Looking does not move `last`: the flood looks, then may still push below
    // what it saw (a node discovered from the plain queue), which a moved `last` would file out of order.
    int32_t top() const {
        if (!b[0].empty()) return (int32_t)(last ^ 0x80000000u);
        if (!known) {
            int i = 1; while (b[i].empty()) ++i;
            low = b[i][0].first; for (const auto& e : b[i]) low = std::min(low, e.first);
            known = true;
        }
        return (int32_t)(low ^ 0x80000000u);
    }
    int32_t pop() {
        if (b[0].empty()) {
            int i = 1; while (b[i].empty()) ++i;
            last = Key(top());
            for (const auto& e : b[i]) b[At(e.first ^ last)].push_back(e);
            b[i].clear();
        }
        const int32_t item = b[0].back().second; b[0].pop_back(); --size; known = false; return item;
    }
};
// Board 11309: what to take off the bilinear value in a cell so that the lower diagonal is a valley line, not a saddle
// (bilinear puts the middle of a diagonal link at the mean of all four corners). Zero on the cell's edges; full
// (the lower diagonal's mean) in the middle. rx, ry in [0, c).
inline int64_t Pinch(int64_t z00, int64_t z10, int64_t z01, int64_t z11, int64_t rx, int64_t ry, int64_t c) {
    const int64_t d = std::abs(z00 + z11 - z10 - z01);
    return (d * rx * (c - rx) / c) * 4 * ry * (c - ry) / (c * c * c);
}
// Value noise in [-32768, 32767] with knots every `period` m, smoothed; x, y in m.
inline int32_t Noise(int64_t x, int64_t y, int64_t period, uint64_t seed) {
    const int64_t i = FloorDiv(x, period), j = FloorDiv(y, period);
    auto fade = [](int64_t t) { return (t * t * (3 * 65536 - 2 * t)) >> 32; }; // t and the result in 1/65536
    const int64_t u = fade((x - i * period) * 65536 / period), v = fade((y - j * period) * 65536 / period);
    auto knot = [&](int64_t a, int64_t b) { return (int64_t)(Hash32(seed ^ ((uint64_t)a * 0x8da6b343u) ^ ((uint64_t)b * 0xd8163841ull << 20)) >> 16) - 32768; };
    const int64_t lo = knot(i, j) * (65536 - u) + knot(i + 1, j) * u, hi = knot(i, j + 1) * (65536 - u) + knot(i + 1, j + 1) * u;
    return (int32_t)((lo * (65536 - v) + hi * v) >> 32);
}

// Gradient noise on a grid turned by an exact integer ratio (one of 8 right triangles, picked by `turn`), so different uses
// share no axes. 16 gradient directions; same scale as Noise (same spread; extremes reach about +-44000). x, y in m.
inline int32_t TurnedNoise(int64_t x, int64_t y, int64_t period, uint64_t seed, int turn) {
    static const int32_t T[8][3] = { { 3, 4, 5 }, { 12, 5, 13 }, { 8, 15, 17 }, { 24, 7, 25 }, { 20, 21, 29 }, { 9, 40, 41 }, { 45, 28, 53 }, { 11, 60, 61 } };
    static const int32_t G[16][2] = { { 4017, 799 }, { 3406, 2276 }, { 2276, 3406 }, { 799, 4017 }, { -799, 4017 }, { -2276, 3406 }, { -3406, 2276 }, { -4017, 799 },
                                      { -4017, -799 }, { -3406, -2276 }, { -2276, -3406 }, { -799, -4017 }, { 799, -4017 }, { 2276, -3406 }, { 3406, -2276 }, { 4017, -799 } };
    const int32_t* t = T[turn & 7];
    const int64_t rx = FloorDiv(x * t[0] - y * t[1], t[2]) + Hash32(seed ^ 0x6a09e667ull) % (uint64_t)period;
    const int64_t ry = FloorDiv(x * t[1] + y * t[0], t[2]) + Hash32(seed ^ 0xbb67ae85ull) % (uint64_t)period;
    const int64_t i = FloorDiv(rx, period), j = FloorDiv(ry, period);
    const int64_t u = (rx - i * period) * 65536 / period, v = (ry - j * period) * 65536 / period;
    auto fade = [](int64_t s) { const int64_t a = ((s * (6 * s - 15 * 65536)) >> 16) + 10 * 65536; return (((((s * s) >> 16) * s) >> 16) * a) >> 16; };
    auto corner = [&](int cx, int cy) {
        const int32_t* g = G[Hash32(seed ^ ((uint64_t)(i + cx) * 0x8da6b343u) ^ ((uint64_t)(j + cy) * 0xd8163841ull << 20)) >> 28];
        return (g[0] * (u - cx * 65536) + g[1] * (v - cy * 65536)) >> 12;
    };
    const int64_t fu = fade(u), fv = fade(v);
    const int64_t lo = corner(0, 0) * (65536 - fu) + corner(1, 0) * fu, hi = corner(0, 1) * (65536 - fu) + corner(1, 1) * fu;
    return (int32_t)((lo * (65536 - fv) + hi * fv) >> 32);
}

// Where a node sits inside its cell (board 11309): a fixed pseudo-random offset in m from the grid point, up to jitter
// permille of the cell either way. From the cell's size, index and the seed only.
inline void NodeSpot(int64_t i, int64_t j, int cell, int jitter, uint64_t seed, int64_t& ox, int64_t& oy) {
    ox = oy = 0;
    if (!jitter) return;
    const uint32_t h = Hash32(seed ^ 0x51d7348dull ^ ((uint64_t)i * 0x8da6b343u) ^ ((uint64_t)j * 0xd8163841ull << 24) ^ ((uint64_t)cell << 48));
    const int64_t a = (int64_t)cell * jitter / 1000;
    ox = (int64_t)(h & 0xffff) * (2 * a + 1) / 65536 - a; oy = (int64_t)(h >> 16) * (2 * a + 1) / 65536 - a;
}

} // namespace stack

#endif // STACK_LAYER_H

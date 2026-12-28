#ifndef STACK_FRAME_H
#define STACK_FRAME_H

// (#2516 new stack, S1) The frame: runs a list of layers over an area with tiles, halos and threads, stores every output,
// hashes it, times it and draws it. Offline tool (compiled into game_tests only).
#include <map>
#include <string>
#include <vector>
#include "layer.h"

namespace stack {

struct Box { int64_t x0 = 0, y0 = 0, x1 = 0, y1 = 0; }; // m, both ends included

// One stored field: the newest output of `layer` under `name`.
struct Field {
    std::string layer, name, unit;
    int cell = 1;
    int64_t i0 = 0, j0 = 0; int w = 0, h = 0; // global node rectangle
    uint64_t hash = 0;
    std::vector<int32_t> v;
    // where its nodes sit (NodeSpot), for a reader with Layer::nodes; down/flow: the same layer's "down" and "area"
    int jitter = 0; uint64_t seed = 0; const Field *down = nullptr, *flow = nullptr;
    int32_t at(int64_t i, int64_t j) const { // clamped to the rectangle (reached only at the world's edge)
        i = std::clamp<int64_t>(i - i0, 0, w - 1); j = std::clamp<int64_t>(j - j0, 0, h - 1);
        return v[(size_t)j * w + i];
    }
    int32_t sample(int64_t x, int64_t y) const; // integer bilinear at a place in m
    // Catmull-Rom at a place in m: it passes through the nodes, so a finer level keeps the gullies of the one above. In
    // integers, the rows first with 6 bits below the mm.
    int32_t through(int64_t x, int64_t y) const {
        const int64_t c = cell, all = 2 * c * c * c, pi = x / c - (x % c < 0), pj = y / c - (y % c < 0);
        auto weights = [&](int64_t r, int64_t (&w)[4]) {
            w[0] = -r * r * r + 2 * r * r * c - r * c * c; w[1] = 3 * r * r * r - 5 * r * r * c + all;
            w[3] = r * r * r - r * r * c; w[2] = all - w[0] - w[1] - w[3];
        };
        auto floorDiv = [](int64_t a, int64_t b) { return a / b - (a % b < 0); };
        int64_t wx[4], wy[4]; weights(x - pi * c, wx); weights(y - pj * c, wy);
        int64_t sum = 0;
        for (int b = 0; b < 4; ++b) {
            int64_t row = 0;
            for (int a = 0; a < 4; ++a) row += wx[a] * at(pi + a - 1, pj + b - 1);
            sum += wy[b] * floorDiv(row * 64 + all / 2, all);
        }
        return (int32_t)floorDiv(sum + all * 32, all * 64);
    }
    // `through`, held between the lowest and highest of the four nodes round the place: no lip and no trough beside a cliff.
    int32_t between(int64_t x, int64_t y) const {
        const int64_t pi = x / cell - (x % cell < 0), pj = y / cell - (y % cell < 0);
        const int32_t a = at(pi, pj), b = at(pi + 1, pj), c = at(pi, pj + 1), d = at(pi + 1, pj + 1);
        return std::clamp(through(x, y), std::min({ a, b, c, d }), std::max({ a, b, c, d }));
    }
    // Cubic B-spline through the nodes round a place in m (it smooths, it does not pass through them), in integers. The rows
    // are summed first and keep 6 bits below the mm, so nothing overflows for cells up to 400 m.
    int32_t spline(int64_t x, int64_t y) const {
        const int64_t c = cell, all = 6 * c * c * c, pi = x / c - (x % c < 0), pj = y / c - (y % c < 0);
        auto weights = [&](int64_t r, int64_t (&w)[4]) {
            const int64_t s = c - r;
            w[0] = s * s * s; w[1] = 3 * r * r * r - 6 * r * r * c + 4 * c * c * c; w[3] = r * r * r; w[2] = all - w[0] - w[1] - w[3];
        };
        auto floorDiv = [](int64_t a, int64_t b) { return a / b - (a % b < 0); };
        int64_t wx[4], wy[4]; weights(x - pi * c, wx); weights(y - pj * c, wy);
        int64_t sum = 0;
        for (int b = 0; b < 4; ++b) {
            int64_t row = 0;
            for (int a = 0; a < 4; ++a) row += wx[a] * at(pi + a - 1, pj + b - 1);
            sum += wy[b] * floorDiv(row * 64 + all / 2, all);
        }
        return (int32_t)floorDiv(sum + all * 32, all * 64);
    }
};

enum class Order { Forward, Reverse, Shuffled };

struct Config {
    Box world, area;        // area: what must come out; World-scope layers cover the world
    uint64_t seed = 42;
    int tile = 256;         // nodes; must not change any result
    int threads = 1;
    Order order = Order::Forward;
    std::string dir;        // stored outputs; empty: memory only
    std::string only;       // run this layer alone on the frozen stored outputs under it
    bool fresh = false;     // ignore what is stored
};

struct Timing {
    std::string layer;
    int cell = 0;
    bool cached = false;
    size_t nodes = 0;       // computed, whole tiles
    int tiles = 0;
    double seconds = 0;     // wall, the layer with its inputs, hash and save
    double kernel = 0;      // thread seconds inside the kernel
    double inputs = 0;      // thread seconds resampling inputs
    double store = 0;       // wall seconds hashing and saving
    size_t stored = 0;      // bytes of its outputs
    size_t working = 0;     // bytes of per-thread tile buffers
    long peakKb = 0;        // process peak while it ran (Linux; 0 elsewhere)
};

struct Result {
    bool ok = false;
    std::string error;
    std::map<std::string, Field> fields; // every layer's outputs, by "layer.name"
    std::map<std::string, std::string> newest; // name -> the "layer.name" the last layer left
    const Field& at(const std::string& name) const { auto it = newest.find(name); return fields.at(it == newest.end() ? name : it->second); }
    std::vector<Timing> times;
    double seconds = 0;
};

Result Run(const std::vector<Layer>& layers, const Config& cfg);

// A layer's input row: nodes [x0, x0 + n) of row j at cell size `cell`, from the field at its own.
void ResampleRow(const Field& f, int cell, int64_t x0, int64_t j, int n, int32_t* out);
// Hash of a field over the nodes inside a box only, so runs with different tiles or regions can be compared.
uint64_t HashIn(const Field& f, const Box& box);

std::string Table(const Result& r);
void WritePng(const std::string& path, int w, int h, const std::vector<uint8_t>& rgb);
void Picture(const Field& f, const Box& box, const std::string& path, int maxPx = 1600);
// Relief of `height` with the water on it: lakes from `lake` (mm), rivers from `area` (1000 m2, from minArea up).
void Map(const Field& height, const Field& area, const Field& lake, int32_t minArea, const Box& box, const std::string& path, int maxPx = 1600);

} // namespace stack

#endif // STACK_FRAME_H

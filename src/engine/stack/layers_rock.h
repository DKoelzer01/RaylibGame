#ifndef STACK_LAYERS_ROCK_H
#define STACK_LAYERS_ROCK_H

// (#2516 new stack, S2) Layer 1, simple: start relief, uplift, rain and the rock. The rock is an integer table per column
// (bed offset and bed thickness, mm) that the layers above only read; RockHard is the 3D function over it.
#include "layer.h"

namespace stack {

// Hardness 200 (soft) to 1000 of the bed at height h.
inline int32_t RockHard(int32_t bed, int32_t thick, int32_t h) {
    return 200 + (int32_t)(Hash32((uint64_t)FloorDiv((int64_t)h - bed, std::max(1000, thick))) % 801u);
}

// Setting warp (m, board 11353): the start relief is read at places shifted by up to this much, a fixed smooth shift from
// the seed about 3.6 km long, which bends valleys and ridges together before any erosion runs. 0: not shifted.
// Outputs: height mm, uplift mm per step of layer 2, rain permille, bed mm, thick mm.
inline void RockClimate(const Tile& t) {
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const int64_t px = (t.i0 + x) * t.cell, py = (t.j0 + y) * t.cell;
            const size_t c = (size_t)y * t.w + x;
            // every use has its own turn of the grid when "turned" (board 11499's order: the grid pattern first)
            auto noise = [&](int64_t ax, int64_t ay, int64_t period, int use) {
                return (int64_t)(t.set[1] ? TurnedNoise(ax, ay, period, t.seed + use, use) : Noise(ax, ay, period, t.seed + use));
            };
            int64_t wx = px, wy = py;
            if (t.set[0]) {
                wx += noise(px, py, 1800, 30) * t.set[0] / 32768;
                wy += noise(px, py, 1800, 31) * t.set[0] / 32768;
            }
            const int64_t cont = noise(wx, wy, 48000, 0), mid = noise(wx, wy, 12000, 1), fine = noise(wx, wy, 2400, 2);
            t.out(0)[c] = (int32_t)((cont * 500000 + mid * 200000 + fine * 40000) / 32768) + 180000;
            const int64_t belt = std::max<int64_t>(0, 32768 - 2 * std::abs(noise(px, py, 30000, 3))); // ranges
            t.out(1)[c] = (int32_t)(belt * 40000 / 32768);
            t.out(2)[c] = (int32_t)(1000 + noise(px, py, 60000, 4) * 700 / 32768);
            // beds tilted and folded: a plane plus two wavelengths of folds
            t.out(3)[c] = (int32_t)(px * 30 - py * 17 + noise(px, py, 9000, 5) * 250000 / 32768 + noise(px, py, 2500, 6) * 40000 / 32768);
            t.out(4)[c] = 60000 + (int32_t)(noise(px, py, 16000, 7) * 30000 / 32768);
        }
}

inline Layer RockClimateLayer() {
    Layer l; l.name = "rock400"; l.cell = 400; l.scope = Scope::World; l.cpu = RockClimate;
    l.settings = { { "warp", 0 }, { "turned", 0 } };
    l.out = { { "height", "mm" }, { "uplift", "mm/step" }, { "rain", "permille" }, { "bed", "mm bed" }, { "thick", "mm bed" } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_ROCK_H

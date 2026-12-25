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
            int64_t wx = px, wy = py;
            if (t.set[0]) {
                wx += (int64_t)Noise(px, py, 1800, t.seed + 30) * t.set[0] / 32768;
                wy += (int64_t)Noise(px, py, 1800, t.seed + 31) * t.set[0] / 32768;
            }
            const int64_t cont = Noise(wx, wy, 48000, t.seed), mid = Noise(wx, wy, 12000, t.seed + 1), fine = Noise(wx, wy, 2400, t.seed + 2);
            t.out(0)[c] = (int32_t)((cont * 500000 + mid * 200000 + fine * 40000) / 32768) + 180000;
            const int64_t belt = std::max<int64_t>(0, 32768 - 2 * std::abs((int64_t)Noise(px, py, 30000, t.seed + 3))); // ranges
            t.out(1)[c] = (int32_t)(belt * 40000 / 32768);
            t.out(2)[c] = (int32_t)(1000 + (int64_t)Noise(px, py, 60000, t.seed + 4) * 700 / 32768);
            // beds tilted and folded: a plane plus two wavelengths of folds
            t.out(3)[c] = (int32_t)(px * 30 - py * 17 + (int64_t)Noise(px, py, 9000, t.seed + 5) * 250000 / 32768 + (int64_t)Noise(px, py, 2500, t.seed + 6) * 40000 / 32768);
            t.out(4)[c] = 60000 + (int32_t)((int64_t)Noise(px, py, 16000, t.seed + 7) * 30000 / 32768);
        }
}

inline Layer RockClimateLayer() {
    Layer l; l.name = "rock400"; l.cell = 400; l.scope = Scope::World; l.cpu = RockClimate;
    l.settings = { { "warp", 0 } };
    l.out = { { "height", "mm" }, { "uplift", "mm/step" }, { "rain", "permille" }, { "bed", "mm bed" }, { "thick", "mm bed" } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_ROCK_H

#ifndef STACK_LAYERS_ROCK_H
#define STACK_LAYERS_ROCK_H

// (#2516 new stack, S2) Layer 1, simple: start relief, uplift, rain and the rock's column fields (rock.h).
#include "rock.h"

namespace stack {

// Setting warp (m, board 11353): the start relief is read at places shifted by up to this much, a fixed smooth shift from
// the seed about 3.6 km long, which bends valleys and ridges together before any erosion runs. 0: not shifted.
// Outputs: height mm, uplift mm per step of layer 2, rain permille, then the rock column: bed mm, granite, basalt,
// karst, seq (rock.h). The rock's noise is always the turned one.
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
            t.out(2)[c] = (int32_t)(1000 + noise(px, py, 60000, 4) * 700 / 32768);
            // Beds: a 40 km swell that leans differently in every region, and folds that run one way in some regions and
            // across it in others (noise drawn out 3 to 1 along two axes, mixed by a regional weight). Seeds from 40 up.
            auto rock = [&](int64_t ax, int64_t ay, int64_t period, int use) { return (int64_t)TurnedNoise(ax, ay, period, t.seed + use, use); };
            const int64_t mix = std::clamp<int64_t>(16384 + rock(px, py, 35000, 40), 0, 32768);
            const int64_t foldA = rock(FloorDiv(px, 3), py, 3500, 41), foldB = rock(px, FloorDiv(py, 3), 3500, 42);
            const int64_t folds = (foldA * mix + foldB * (32768 - mix)) / 32768;
            t.out(3)[c] = (int32_t)(rock(px, py, 40000, 43) * 900000 / 32768 + folds * 200000 / 32768 + rock(px, py, 2500, 44) * 30000 / 32768);
            // The province fields. Turned noise at three sizes on top breaks their borders (board 11564), so granite and basalt
            // are no round blobs; setting "edge" is its strength in percent.
            auto ragged = [&](int use) { return (rock(px, py, 3500, use) / 5 + rock(px, py, 1600, use + 1) / 9 + rock(px, py, 900, use + 2) / 16) * t.set[3] / 100; };
            const int64_t granite = rock(px, py, 14000, 46) + ragged(51);
            t.out(4)[c] = (int32_t)granite;
            t.out(5)[c] = (int32_t)(rock(px, py, 11000, 47) + ragged(54));
            t.out(6)[c] = (int32_t)(rock(px, py, 10000, 49) + rock(px, py, 3000, 45) / 6);
            // Uplift: ranges, plus what lifted the granite cores to the surface ("core" mm a step), rising smoothly from the
            // outer edge of the marble rim to the core's border, so there is no step.
            const int64_t belt = std::max<int64_t>(0, 32768 - 2 * std::abs(noise(px, py, 30000, 3)));
            const int64_t q = std::clamp<int64_t>((granite - MARBLE_AT) * 32768 / (GRANITE_AT - MARBLE_AT), 0, 32768);
            const int64_t rise = q * q / 32768 * (3 * 32768 - 2 * q) / 32768; // smoothstep
            t.out(1)[c] = (int32_t)(belt * 40000 / 32768 + rise * t.set[2] / 32768);
            t.out(7)[c] = (int32_t)std::clamp<int64_t>(32768 + rock(px, py, 20000, 50) * 2, 0, 65535);
            t.out(8)[c] = 4000; t.out(9)[c] = 0; // no faults here (layers_plates.h has them)
        }
}

inline Layer RockClimateLayer() {
    Layer l; l.name = "rock400"; l.cell = 400; l.scope = Scope::World; l.cpu = RockClimate;
    l.settings = { { "warp", 0 }, { "turned", 1 }, { "core", 9000 }, { "edge", 220 } };
    l.version = 3;
    l.out = { { "height", "mm" }, { "uplift", "mm/step" }, { "rain", "permille" } };
    for (int k = 0; k < kColumnFields; ++k) l.out.push_back({ kColumnName[k], k ? "field" : "mm bed" });
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_ROCK_H

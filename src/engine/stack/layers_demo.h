#ifndef STACK_LAYERS_DEMO_H
#define STACK_LAYERS_DEMO_H

// (#2516 new stack, S1) Two trivial layers that prove the frame: a world-wide coarse one, and a fine region one with a halo.
// A layer file holds only its maths.
#include "layer.h"

namespace stack {

// height (mm) and hard (0..1000) from noise. Settings: relief in m.
inline void DemoBase(const Tile& t) {
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const int64_t px = (t.i0 + x) * t.cell, py = (t.j0 + y) * t.cell;
            const int64_t n = 4 * (int64_t)Noise(px, py, 12800, t.seed) + 2 * (int64_t)Noise(px, py, 3200, t.seed + 1) + Noise(px, py, 800, t.seed + 2);
            t.out(0)[y * t.w + x] = (int32_t)(n * t.set[0] * 1000 / (7 * 32768)) + t.set[0] * 500;
            t.out(1)[y * t.w + x] = (int32_t)((Noise(px, py, 4000, t.seed + 3) + 32768) * 1000 / 65536);
        }
}

// height in, height out: `halo` Jacobi smoothing steps, then roughness that grows with hardness. Settings: roughness in mm.
inline void DemoDetail(const Tile& t) {
    const int H = t.halo, S = t.stride, W = t.w + 2 * H, D = t.h + 2 * H;
    std::vector<int32_t> a(t.inputs[0], t.inputs[0] + (size_t)W * D), b(a);
    for (int s = 1; s <= H; ++s) { // after step s the values are whole `s` nodes inside the buffer's edge
        for (int y = s; y < D - s; ++y)
            for (int x = s; x < W - s; ++x) {
                const size_t c = (size_t)y * S + x;
                b[c] = (int32_t)FloorDiv((int64_t)a[c] * 4 + a[c - 1] + a[c + 1] + a[c - S] + a[c + S] + 4, 8);
            }
        a.swap(b);
    }
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const int64_t px = (t.i0 + x) * t.cell, py = (t.j0 + y) * t.cell;
            const int64_t n = Noise(px, py, 200, t.seed + 7);
            t.out(0)[y * t.w + x] = a[(size_t)(y + H) * S + x + H] + (int32_t)(n * t.set[0] * t.in(1)[y * S + x] / (32768 * 1000));
        }
}

inline std::vector<Layer> DemoStack() {
    Layer base; base.name = "base400"; base.cell = 400; base.scope = Scope::World; base.out = { { "height", "mm" }, { "hard", "permille" } };
    base.settings = { { "relief_m", 600 } }; base.cpu = DemoBase;
    Layer detail; detail.name = "detail25"; detail.cell = 25; detail.halo = 8; detail.in = { "height", "hard" }; detail.out = { { "height", "mm" } };
    detail.settings = { { "rough_mm", 4000 } }; detail.cpu = DemoDetail;
    return { base, detail };
}

} // namespace stack

#endif // STACK_LAYERS_DEMO_H

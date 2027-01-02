#ifndef STACK_LAYERS_UNDER_H
#define STACK_LAYERS_UNDER_H

// (#2516 new stack) Layer 5, simple: underground water, springs, cave skeleton, at 25 m per tile. The water table rises from
// rivers, lakes and the sea at a slope set by the rock (flat in soluble rock), Jacobi with halo >= steps; it never lies
// above the ground nor more than "deep" below it. A spring is where it meets a slope. A cave passage follows the table in
// soluble rock along the zero lines of a noise, so passages are curves that carry on across tiles. Changes no ground.
#include "rock.h"

namespace stack {

// Inputs: height, area, lake, the rock column. Settings: wet (area from which a node holds the table, 1000 m2), rise and
// rise_sol (mm per m), deep_m. Outputs: table mm, spring 0/1, cavez mm (passage floor), caver mm (radius, 0: none).
inline void Under(const Tile& t) {
    const int H = t.halo, S = t.stride, D = t.h + 2 * H;
    const size_t N = (size_t)S * D;
    const int32_t *h = t.inputs[0], *area = t.inputs[1], *lake = t.inputs[2];
    Columns rock;
    for (int k = 0; k < kColumnFields; ++k) rock.f[k] = t.inputs[3 + k];
    constexpr int32_t kNone = INT32_MAX / 2;
    std::vector<int32_t> a(N), rise(N);
    for (size_t c = 0; c < N; ++c) {
        const bool wet = h[c] <= 0 || area[c] >= t.set[0] || lake[c] > 1000;
        a[c] = wet ? std::max(0, h[c] + lake[c]) : kNone; // a wet source never seeds below sea level
        rise[c] = t.cell * (RockSoluble(rock.at(c), h[c] - 10000) >= 500 ? t.set[2] : t.set[1]);
    }
    std::vector<int32_t> b(a);
    for (int s = 1; s <= H; ++s) {
        for (int y = s; y < D - s; ++y)
            for (int x = s; x < S - s; ++x) {
                const size_t c = (size_t)y * S + x;
                const int32_t straight = std::min({ a[c - 1], a[c + 1], a[c - S], a[c + S] }), across = std::min({ a[c - S - 1], a[c - S + 1], a[c + S - 1], a[c + S + 1] });
                int32_t v = a[c];
                if (straight < kNone) v = std::min(v, straight + rise[c]);
                if (across < kNone) v = std::min(v, (int32_t)(across + (int64_t)rise[c] * 1448 / 1024));
                b[c] = v;
            }
        a.swap(b);
    }
    const int32_t deep = t.set[3] * 1000;
    auto table = [&](size_t c) { return a[c] >= kNone ? h[c] - deep : std::max(h[c] - deep, std::min(std::max(0, h[c] + lake[c]), a[c])); };
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t c = (size_t)(y + H) * S + x + H, o = (size_t)y * t.w + x;
            const int64_t i = t.i0 + x, j = t.j0 + y, px = i * t.cell, py = j * t.cell;
            const int32_t w = table(c);
            t.out(0)[o] = w;
            if (h[c] <= 0 || lake[c] > 1000) continue;
            const int32_t low = std::min({ h[c - 1], h[c + 1], h[c - S], h[c + S] });
            if (area[c] < t.set[0] && w >= h[c] - 300 && h[c] - low > t.cell * 120
                && (Hash32(t.seed ^ 0x5b41u ^ ((uint64_t)i * 0x8da6b343u) ^ ((uint64_t)j * 0xd8163841ull << 24)) & 15) == 0) t.out(1)[o] = 1;
            const Column col = rock.at(c);
            if (h[c] - w >= 3000 && RockSoluble(col, w) >= 500) {
                const int32_t n = TurnedNoise(px, py, 700, t.seed + 31, 1) + TurnedNoise(px, py, 190, t.seed + 32, 5) / 4;
                if (std::abs(n) < 2200) {
                    t.out(2)[o] = w;
                    t.out(3)[o] = 1500 + (int32_t)((int64_t)std::abs(TurnedNoise(px, py, 300, t.seed + 33, 3)) * 3000 / 32768);
                }
            }
        }
}

inline Layer UnderLayer() {
    Layer l; l.version = 3; l.name = "under25"; l.smooth = 1; l.cell = 25; l.halo = 24; l.cpu = Under;
    l.in = { "height", "area", "lake" };
    for (const char* n : kColumnName) l.in.push_back(n);
    l.out = { { "table", "mm" }, { "spring", "flag" }, { "cavez", "mm" }, { "caver", "mm radius" } };
    l.settings = { { "wet", 500 }, { "rise", 40 }, { "rise_sol", 5 }, { "deep_m", 60 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_UNDER_H

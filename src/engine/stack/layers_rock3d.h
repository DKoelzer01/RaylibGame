#ifndef STACK_LAYERS_ROCK3D_H
#define STACK_LAYERS_ROCK3D_H

// (#2516 new stack) Layer 7, simple: undercuts and overhangs at 2 m, only on steep faces and steep river banks. One cavity
// per column: where a soft bed lies under a hard one and lower ground is within reach, the soft bed is gone, so the hard
// bed hangs over it. Outputs the cavity only (gaplo..gaphi is air, the ground above and below is rock); the height stays.
#include "rock.h"

namespace stack {

// Inputs: height, area, the rock column. Settings: steep (fall in permille of the distance over 3 nodes), reach (nodes the
// soft bed can recede), look_m (how far below the ground a soft bed is sought). Outputs: gaplo mm, gaphi mm (equal: none).
inline void Rock3d(const Tile& t) {
    const int H = t.halo, S = t.stride, R = std::min(t.set[1], H);
    const int32_t *h = t.inputs[0], *area = t.inputs[1];
    Columns rock;
    for (int k = 0; k < kColumnFields; ++k) rock.f[k] = t.inputs[2 + k];
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t c = (size_t)(y + H) * S + x + H, o = (size_t)y * t.w + x;
            if (h[c] <= 0) continue;
            const int32_t fall = h[c] - std::min({ h[c - 3], h[c + 3], h[c - 3 * S], h[c + 3 * S] });
            const int64_t need = (int64_t)3 * t.cell * t.set[0] * (area[c] >= 500 ? 6 : 10) / 10; // mm
            if (fall < need) continue; // flat ground is skipped
            const Column col = rock.at(c);
            if (Massive(col, h[c]) >= 0) continue;
            // how far the soft bed has receded varies along the face
            const int64_t px = (t.i0 + x) * t.cell, py = (t.j0 + y) * t.cell;
            const int reach = 1 + (int)((int64_t)(TurnedNoise(px, py, 30, t.seed + 71, 4) + 32768) * R / 65536);
            int32_t low = h[c];
            for (int v = -reach; v <= reach; ++v)
                for (int u = -reach; u <= reach; ++u)
                    if (u * u + v * v <= reach * reach) low = std::min(low, h[c + (ptrdiff_t)v * S + u]);
            int32_t hi = 0, lo = 0; bool hard = false, open = false;
            for (int32_t z = h[c] - 500; z > h[c] - t.set[2] * 1000; z -= 500) {
                const bool soft = RockHard(col, z, t.cell) <= WEAK_HARD;
                if (!open) {
                    if (!soft) hard = true;
                    else if (hard) { open = true; hi = z + 250; lo = z - 250; }
                } else if (soft) lo = z - 250;
                else break;
            }
            if (!open) continue;
            lo = std::max(lo, low);
            if (hi - lo >= 1000) { t.out(0)[o] = lo; t.out(1)[o] = std::min(hi, h[c] - 500); }
        }
}

inline Layer Rock3dLayer() {
    Layer l; l.version = 2; l.name = "rock3d2"; l.smooth = 1; l.cell = 2; l.halo = 4; l.cpu = Rock3d;
    l.in = { "height", "area" };
    for (const char* n : kColumnName) l.in.push_back(n);
    l.out = { { "gaplo", "mm" }, { "gaphi", "mm" } };
    l.settings = { { "steep", 700 }, { "reach", 4 }, { "look_m", 30 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_ROCK3D_H

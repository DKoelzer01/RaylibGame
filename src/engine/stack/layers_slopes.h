#ifndef STACK_LAYERS_SLOPES_H
#define STACK_LAYERS_SLOPES_H

// (#2516 new stack, S2) Layer 6, simple: slope failure by rock at 10 m, per tile. Jacobi steps, each reading two
// rings, so the halo is twice the number of steps: a face steeper than its bed can stand sheds a sixteenth of the excess to each lower neighbour. River nodes keep
// their height (the river takes the scree away). Flat ground is skipped.
// What a node stands is the mean of the beds between its two neighbours, not the bed at its own height: where the
// ground falls more than a bed a node, neighbours stood in beds of quite different strength and soft ones sank alone, as
// one-node dents (board 12168).
#include <cstdlib>
#include "layers_rock.h"

namespace stack {

// Inputs: height, the rock column, area. Settings: roughness in mm on hard rock. Outputs: height mm, scree mm (signed change).
inline void Slopes(const Tile& t) {
    static const int32_t least = getenv("RAYLIBGAME_PROBE6809_KM1") ? 1000 : 2000; // (#6809 probe) rivers protected from 1 km2
    const int H = t.halo, S = t.stride, W = t.w + 2 * H, D = t.h + 2 * H;
    const size_t N = (size_t)W * D;
    const int32_t *h = t.inputs[0], *area = t.inputs[1 + kColumnFields];
    Columns rock;
    for (int k = 0; k < kColumnFields; ++k) rock.f[k] = t.inputs[1 + k];
    std::vector<int32_t> a(h, h + N), b(a), stand(N);
    for (size_t c = 0; c < N; ++c) { // start with roughness, so there is something for the slopes to work on
        const int64_t px = (t.i0 - H + (int64_t)(c % W)) * t.cell, py = (t.j0 - H + (int64_t)(c / W)) * t.cell;
        if (area[c] < 2000) a[c] += (int32_t)((int64_t)(t.set[1] ? TurnedNoise(px, py, 80, t.seed + 9, 6) : Noise(px, py, 80, t.seed + 9)) * t.set[0] * RockHard(rock.at(c), a[c], t.cell) / (32768 * 1000));
    }
    b = a;
    for (int s = 2; s <= H; s += 2) {
        for (int y = s - 1; y < D - s + 1; ++y) // what a node can stand against its neighbour, mm over one cell
            for (int x = s - 1; x < W - s + 1; ++x) {
                const size_t c = (size_t)y * W + x;
                const int32_t face = std::max(std::abs(a[c + 1] - a[c - 1]), std::abs(a[c + S] - a[c - S])); // mm of height from neighbour to neighbour
                stand[c] = t.cell * (RockHard(rock.at(c), a[c], std::max(t.cell, face / 200)) * 2 - 100); // RockHard's span is 200 mm a m of cell
            }
        for (int y = s; y < D - s; ++y)
            for (int x = s; x < W - s; ++x) {
                const size_t c = (size_t)y * S + x;
                const size_t nb[8] = { c - 1, c + 1, c - S, c + S, c - S - 1, c - S + 1, c + S - 1, c + S + 1 };
                int32_t d = 0;
                if (!t.set[2]) { // 4 neighbours, a sixteenth of the excess each
                    for (int k = 0; k < 4; ++k) {
                        const size_t o = nb[k];
                        const int32_t fall = a[c] - a[o];
                        if (fall > stand[c]) d -= (fall - stand[c]) / 16;
                        else if (-fall > stand[o]) d += (-fall - stand[o]) / 16;
                    }
                } else { // 8: a diagonal is 1448/1024 long; a 24th straight and a 48th diagonal, a quarter in all as before
                    for (int k = 0; k < 8; ++k) {
                        const size_t o = nb[k];
                        const int64_t len = k < 4 ? 1024 : 1448;
                        const int32_t fall = a[c] - a[o], mine = (int32_t)(stand[c] * len >> 10), its = (int32_t)(stand[o] * len >> 10);
                        if (fall > mine) d -= (fall - mine) / (k < 4 ? 24 : 48);
                        else if (-fall > its) d += (-fall - its) / (k < 4 ? 24 : 48);
                    }
                }
                b[c] = area[c] < least ? a[c] + d : a[c]; // (probe, never merge)
            }
        a.swap(b);
    }
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t c = (size_t)(y + H) * S + x + H;
            t.out(0)[y * t.w + x] = a[c];
            t.out(1)[y * t.w + x] = a[c] - h[c];
        }
}

inline Layer SlopesLayer() {
    Layer l; l.name = "slopes10"; l.cell = 10; l.halo = 24; l.cpu = Slopes;
    l.in = { "height" };
    for (const char* n : kColumnName) l.in.push_back(n);
    l.in.push_back("area");
    l.version = 7;
    l.out = { { "height", "mm" }, { "scree", "mm change" } };
    l.smooth = 5; // keeps the crests of the 25 m ground
    l.settings = { { "rough_mm", 0 }, { "turned", 1 }, { "eight", 1 } }; // rough_mm was 3000: 80 m noise, the even quilt of bumps (board 11870)
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_SLOPES_H

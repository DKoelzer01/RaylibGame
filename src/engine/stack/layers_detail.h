#ifndef STACK_LAYERS_DETAIL_H
#define STACK_LAYERS_DETAIL_H

// (#2516 new stack) The detail mask, step 1 of the rock and surface detail trial (notes/terrain/2026-12-27-detail-layer.md
// section 6): where the finished 1 m rock bricks of the later steps go. A node is marked when the ground falls over the
// slope setting over 3 nodes and the bed at its height is hard. Nothing is changed: the output is only the mask.
// Behind --detail (RAYLIBGAME_STACK_DETAIL=1), off by default.
#include "rock.h"

namespace stack {

// Inputs: height (mm), the rock column. Settings: slope, slope2, slope3 (permille, 700 = 0.7). Outputs: rockmask,
// rockmask1000, rockmask1400, each 1 where the ground is steep on a hard bed at its setting, else 0. The fall is
// per axis (the larger fall to c-3 / c+3, at least 0), and marked when fx*fx + fy*fy > need*need, so a slope
// running diagonally is measured by its true fall, not by 0.71 of it on each axis.
inline void DetailMask(const Tile& t) {
    const int H = t.halo, S = t.stride;
    const int32_t* h = t.inputs[0];
    Columns rock;
    for (int k = 0; k < kColumnFields; ++k) rock.f[k] = t.inputs[1 + k];
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t c = (size_t)(y + H) * S + x + H, o = (size_t)y * t.w + x;
            for (int q = 0; q < 3; ++q) {
                int32_t m = 0;
                if (h[c] > 0) {
                    const int64_t fx = std::max({ 0, h[c] - h[c - 3], h[c] - h[c + 3] });
                    const int64_t fy = std::max({ 0, h[c] - h[c - 3 * S], h[c] - h[c + 3 * S] });
                    const int64_t need = (int64_t)t.set[q] * 3 * t.cell; // mm over 3 nodes: fall over this is slope over the setting
                    if (fx * fx + fy * fy > need * need && RockHard(rock.at(c), h[c], t.cell) > WEAK_HARD) m = 1;
                }
                t.out(q)[o] = m;
            }
        }
}

inline Layer DetailMaskLayer() {
    Layer l; l.version = 2; l.name = "detailmask"; l.smooth = 1; l.cell = 2; l.halo = 3; l.cpu = DetailMask;
    l.in = { "height" };
    for (const char* n : kColumnName) l.in.push_back(n);
    l.out = { { "rockmask", "flag" }, { "rockmask1000", "flag" }, { "rockmask1400", "flag" } };
    l.settings = { { "slope", 700 }, { "slope2", 1000 }, { "slope3", 1400 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_DETAIL_H

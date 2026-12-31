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

// (#2516 step 2) The surface recipes: the 2 m heights moved by rock type, behind --surf (RAYLIBGAME_STACK_SURF=1),
// off by default. smooth = 0: every input is bilinear, so at amplitude 0 the layer is the identity at every 2 m node
// (the mask and gaphi keep their own smooth = 1 spline heights, computed below surf2). Wet nodes keep their height;
// dry nodes are clamped by the highest bound that applies (1 mm sea floor, a wet neighbour's level, gaphi + 500 over
// a cavity), downward offsets only.
inline int32_t SurfMove(int32_t h, int32_t offset, bool wet, int32_t bound) {
    if (wet) return h;
    if (offset >= 0) return h + offset;
    return std::max(h + offset, std::min(h, bound));
}

// One node's offset by rock type. Chunky (granite, basalt, marble): blocks of the amplitude, crack spacing by fault
// strength. Bedded (sandstone, limestone): no height recipe — 2 m nodes cannot show beds (15787); beds belong to
// step 3's bricks. Shale: soft, scaled by the loose depth over the node (loose 0: no offset).
inline int32_t SurfOffset(Rock type, int32_t h, const Column& rock, int32_t loose, int64_t px, int64_t py, uint64_t seed, int32_t amplitude) {
    if (type == kShale) {
        if (loose <= 0) return 0;
        const int scale = loose >= 1000 ? 1000 : loose;
        const int32_t noise = std::clamp<int32_t>(TurnedNoise(px, py, 12, seed + 0x57, 5), -32768, 32767);
        return (int32_t)((int64_t)noise * (amplitude / 4) * scale / 32768 / 1000);
    }
    if (type == kSandstone || type == kLimestone) return 0;
    // Fixed periods, mixed by `broken` (the fault's permille, as in QuickRock): fault is a signed distance, not a
    // strength, so a period from it would break every 125 m on one side.
    const int d = std::abs(rock.fault);
    const int broken = rock.faultw <= 0 || d >= 225 ? 0 : std::min(rock.faultw, 1000) * std::min(150, 225 - d) / 150;
    const int32_t n1 = std::clamp<int32_t>(TurnedNoise(px, py, 24, seed + 0x53 + (uint64_t)type * 0x9e37, 3), -32768, 32767); // quiet rock
    const int32_t n2 = std::clamp<int32_t>(TurnedNoise(px, py, 8, seed + 0x54 + (uint64_t)type * 0x9e37, 3), -32768, 32767); // broken: cracks closer
    const int32_t noise = (int32_t)(((int64_t)n1 * (1000 - broken) + (int64_t)n2 * broken) / 1000);
    return ((noise + 32768) * 5 / 65536 - 2) * (amplitude / 4); // five steps of amplitude / 4, up to amplitude / 2
}

inline void SurfaceRecipes(const Tile& t) {
    const int H = t.halo, S = t.stride;
    const int amplitude = std::clamp<int>(t.set[0], 0, 1000);
    const bool withCourse = t.set[1] != 0, withLoose = t.set[2] != 0, withRock3d = t.set[3] != 0, withCreek = t.set[4] != 0;
    const int32_t* h = t.inputs[0], *lake = t.inputs[1];
    Columns rock;
    for (int k = 0; k < kColumnFields; ++k) rock.f[k] = t.inputs[2 + k];
    int idx = 2 + kColumnFields;
    const int32_t* water = nullptr, *deep = nullptr, *loose = nullptr, *gaphi = nullptr, *gaplo = nullptr, *creek = nullptr;
    if (withCourse) { water = t.inputs[idx++]; deep = t.inputs[idx++]; }
    if (withLoose) loose = t.inputs[idx++];
    if (withRock3d) { gaphi = t.inputs[idx++]; gaplo = t.inputs[idx++]; }
    if (withCreek) creek = t.inputs[idx++];
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t c = (size_t)(y + H) * S + x + H, o = (size_t)y * t.w + x;
            const bool wet = h[c] <= 0 || lake[c] >= 500 || (withCourse && water[c] < 0) || (withCreek && creek[c] < 0);
            int32_t bound = 1;
            if (withRock3d && gaphi[c] > gaplo[c]) bound = std::max(bound, gaphi[c] + 500);
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    if (!dx && !dy) continue;
                    const size_t n = c + (size_t)dy * S + dx;
                    if (lake[n] >= 500) bound = std::max(bound, h[n] + lake[n]);
                    if (withCourse && water[n] < 0) bound = std::max(bound, h[n] + deep[n]);
                    if (withCreek && creek[n] < 0) bound = std::max(bound, h[n]);
                }
            const Column col = rock.at(c);
            const Rock type = RockAt(col, h[c]);
            const int32_t offset = SurfOffset(type, h[c], col, loose ? loose[c] : 0, (t.i0 + x) * (int64_t)t.cell, (t.j0 + y) * (int64_t)t.cell, t.seed, amplitude);
            t.out(0)[o] = SurfMove(h[c], offset, wet, bound);
            t.out(1)[o] = (int32_t)type;
        }
}

inline Layer SurfLayer(bool withCourse, bool withLoose, bool withRock3d, bool withCreek) {
    Layer l; l.version = 1; l.name = "surf2"; l.smooth = 0; l.cell = 2; l.halo = 1; l.cpu = SurfaceRecipes;
    l.in = { "height", "lake" };
    for (const char* n : kColumnName) l.in.push_back(n);
    if (withCourse) { l.in.push_back("water"); l.in.push_back("deep"); }
    if (withLoose) l.in.push_back("loose");
    if (withRock3d) { l.in.push_back("gaphi"); l.in.push_back("gaplo"); }
    if (withCreek) l.in.push_back("creek");
    l.out = { { "height", "mm" }, { "surf", "flag" } };
    l.settings = { { "amplitude", 300 }, { "course", withCourse ? 1 : 0 }, { "loose", withLoose ? 1 : 0 }, { "rock3d", withRock3d ? 1 : 0 }, { "creek", withCreek ? 1 : 0 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_DETAIL_H

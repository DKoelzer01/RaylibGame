#ifndef STACK_LAYERS_CREEK_H
#define STACK_LAYERS_CREEK_H

// (#2516 new stack, boards 11826, 11878) The fine waterways: every link of the 25 m drainage tree below the rivers course10
// draws (area under its min_area), cut into the ground as a draw or a creek along a bent curve through the tree. So it joins
// the rivers, and needs no flow count of its own. Spacing by rock and rain: the area a draw starts at is low in shale and
// high in hard rock (area is rain-weighted). Depth and the walls' slope by rock. A creek holds water only with enough flow,
// 1 to 5 m wide; below that the bed is dry. A node reads only tree nodes within the halo, so it is a TILES layer.
#include <array>
#include "layers_valley.h"

namespace stack {

// Inputs: height (this cell), area, down of rivers25 (nearest node), lake, the rock column. Settings: head (1000 m2 a draw
// starts at in average rock), max_area (1000 m2: from here the river layers draw it), wet (1000 m2: water from here),
// depth (mm at max_area in average rock), bend (m). Outputs: height mm, creek mm (distance to the water's edge, below 0 in
// the water; 50000 and more: none), draw mm cut.
inline void Creek(const Tile& t) {
    const int H = t.halo, S = t.stride, W = t.w + 2 * H, D = t.h + 2 * H;
    const int c = t.cell, pc = 25;
    const int64_t head = t.set[0], most = t.set[1], wet = t.set[2], deepest = t.set[3], bend = t.set[4];
    const int64_t x0 = (t.i0 - H) * c, y0 = (t.j0 - H) * c;
    const int32_t *h = t.inputs[0], *area = t.inputs[1], *down = t.inputs[2], *lake = t.inputs[3];
    Columns rock;
    for (int k = 0; k < kColumnFields; ++k) rock.f[k] = t.inputs[4 + k];
    const int64_t I0 = FloorDiv(x0 + pc - 1, pc), J0 = FloorDiv(y0 + pc - 1, pc);
    const int NW = (int)(FloorDiv(x0 + (int64_t)(W - 1) * c, pc) - I0 + 1), ND = (int)(FloorDiv(y0 + (int64_t)(D - 1) * c, pc) - J0 + 1);
    const size_t M = (size_t)NW * ND;
    std::vector<int32_t> na(M), next(M, -1), donor(M, -1), nz(M), soft(M);
    std::vector<uint8_t> drawn(M, 0);
    auto local = [&](int n) {
        const int64_t x = FloorDiv((I0 + n % NW) * pc - x0 + c / 2, c), y = FloorDiv((J0 + n / NW) * pc - y0 + c / 2, c);
        return (size_t)std::clamp<int64_t>(y, 0, D - 1) * S + (size_t)std::clamp<int64_t>(x, 0, W - 1);
    };
    for (size_t n = 0; n < M; ++n) {
        const size_t g = local((int)n);
        const int64_t px = (I0 + (int64_t)(n % NW)) * pc, py = (J0 + (int64_t)(n / NW)) * pc;
        na[n] = area[g]; nz[n] = h[g];
        const int32_t hard = BedHard(rock.at(g), h[g], c, BedAt(px, py, t.seed));
        soft[n] = 1180 - hard; // 30 (hardest) to 1080
        const int64_t starts = head * (250 + (int64_t)hard * hard / 300) / 1250; // shale a quarter, granite three times
        drawn[n] = h[g] > 500 && area[g] >= starts && area[g] < most && down[g] >= 0 && lake[g] < 300;
    }
    for (size_t n = 0; n < M; ++n) {
        const int32_t d = down[local((int)n)];
        if (d < 0) continue;
        const int x = (int)(n % NW) + d % 3 - 1, y = (int)(n / NW) + d / 3 - 1;
        if (x >= 0 && y >= 0 && x < NW && y < ND) next[n] = y * NW + x;
    }
    for (size_t n = 0; n < M; ++n) {
        const int32_t r = next[n];
        if (r >= 0 && (donor[r] < 0 || na[n] > na[donor[r]])) donor[r] = (int32_t)n;
    }
    struct Spot { int64_t x = 0, y = 0; bool set = false; };
    std::vector<Spot> spot(M);
    auto place = [&](int32_t n) -> const Spot& { // dm
        Spot& s = spot[n];
        if (s.set) return s;
        int64_t sx = (I0 + n % NW) * pc * 10 * 2, sy = (J0 + n / NW) * pc * 10 * 2, sw = 2;
        if (donor[n] >= 0 && next[n] >= 0) for (const int32_t q : { donor[n], next[n] }) { sx += (I0 + q % NW) * pc * 10; sy += (J0 + q / NW) * pc * 10; ++sw; }
        s.x = FloorDiv(sx, sw); s.y = FloorDiv(sy, sw);
        const int64_t mx = s.x / 10, my = s.y / 10;
        s.x += bend * 10 * TurnedNoise(mx, my, 60, t.seed + 0xD0, 2) / 32768;
        s.y += bend * 10 * TurnedNoise(mx, my, 60, t.seed + 0xD1, 5) / 32768;
        s.set = true;
        return s;
    };
    const size_t N = (size_t)W * D;
    std::vector<int32_t> cap(N, INT32_MAX), water(N, 50000);
    std::vector<uint8_t> floor(N, 0); // in the bed itself
    constexpr int64_t reach = 20; // m
    for (size_t n = 0; n < M; ++n) {
        const int32_t r = next[n];
        if (!drawn[n] || r < 0) continue;
        const int32_t nodes[4] = { donor[n] >= 0 ? donor[n] : (int32_t)n, (int32_t)n, r, next[r] >= 0 ? next[r] : r };
        std::array<int64_t, 4> x, y;
        for (int k = 0; k < 4; ++k) { const Spot& s = place(nodes[k]); x[k] = s.x; y[k] = s.y; }
        const int64_t za = nz[n], zb = std::min<int64_t>(nz[r], za);
        const int64_t root = (int64_t)Isqrt((uint64_t)std::max(1, na[n]) * 1000000 / (uint64_t)most); // 0..1000: root of area over max_area
        const int64_t soaked = std::clamp<int64_t>(soft[n], 150, 1000);
        const int64_t full = (int64_t)Isqrt((uint64_t)root * 1000);               // 0..1000: its fourth root, so small draws still show
        // a draw starts at nothing and deepens with its flow, so it has no step at its head
        const int64_t starts = std::max<int64_t>(1, head * (250 + (int64_t)(1180 - soft[n]) * (1180 - soft[n]) / 300) / 1250);
        const int64_t grown = std::min<int64_t>(1024, 256 + (std::max<int64_t>(0, na[n] - starts)) * 768 / (starts * 3));
        const int64_t depth = (200 + deepest * full / 1000 * (300 + soaked) / 1500) * grown / 1024; // mm
        const int64_t half = 5 + 20 * root / 1000;                                // dm: 1 to 5 m wide
        const int64_t wall = 180 + (1000 - soaked) * 350 / 1000;                  // permille: soft slumps back, hard stands
        const bool water_here = na[n] >= wet;
        constexpr int parts = 3;
        int64_t ax = x[1], ay = y[1];
        for (int p = 1; p <= parts; ++p) {
            int64_t bx, by; RoundedPoint(x, y, p, parts, bx, by);
            const int64_t from = za + (zb - za) * (p - 1) / parts, fall = (zb - za) * p / parts + za - from;
            const int64_t vx = bx - ax, vy = by - ay, len2 = std::max<int64_t>(1, vx * vx + vy * vy);
            const int64_t i1 = std::max<int64_t>(0, FloorDiv(std::min(ax, bx) - reach * 10 - x0 * 10, c * 10)), i2 = std::min<int64_t>(W - 1, FloorDiv(std::max(ax, bx) + reach * 10 - x0 * 10, c * 10) + 1);
            const int64_t j1 = std::max<int64_t>(0, FloorDiv(std::min(ay, by) - reach * 10 - y0 * 10, c * 10)), j2 = std::min<int64_t>(D - 1, FloorDiv(std::max(ay, by) + reach * 10 - y0 * 10, c * 10) + 1);
            for (int64_t j = j1; j <= j2; ++j)
                for (int64_t i = i1; i <= i2; ++i) {
                    const int64_t px = (x0 + i * c) * 10 - ax, py = (y0 + j * c) * 10 - ay;
                    const int64_t u = std::clamp<int64_t>(px * vx + py * vy, 0, len2);
                    const int64_t qx = px - vx * u / len2, qy = py - vy * u / len2, d2 = qx * qx + qy * qy;
                    if (d2 > reach * reach * 100) continue;
                    const int64_t d = Root40(d2); // dm
                    const size_t g = (size_t)j * W + i;
                    if (water_here) water[g] = (int32_t)std::min<int64_t>(water[g], (d - half) * 100);
                    // a bed as wide as the water (at least a node), then walls; steeper far out so the cut ends inside `reach`
                    const int64_t over = std::max<int64_t>(0, d - std::max<int64_t>(half, c * 8)), far = std::max<int64_t>(0, d - 100);
                    // past an end the part's cone climbs as fast as the draw falls, or on steep ground the parts further down would
                    // scallop the bed of those above
                    const int64_t raw = px * vx + py * vy, len = std::max<int64_t>(1, (int64_t)Isqrt((uint64_t)len2));
                    const int64_t beyond = std::abs(raw - u) / len; // dm
                    const int64_t may = beyond * (std::abs(fall) / len + 20) + from + fall * u / len2 - depth + over * wall / 10 + far * far * 2; // mm
                    cap[g] = (int32_t)std::min<int64_t>(cap[g], may);
                    if (over == 0 && beyond == 0) floor[g] = 1;
                }
            ax = bx; ay = by;
        }
    }
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t g = (size_t)(y + H) * W + x + H, in = (size_t)(y + H) * S + x + H, o = (size_t)y * t.w + x;
            int64_t z = h[in];
            // the bed is the draw's own line, smooth along it; the walls only ever lower the ground
            if (lake[in] < 300 && z > 500 && cap[g] != INT32_MAX) z = std::max<int64_t>(floor[g] ? std::min<int64_t>(cap[g], z + 300) : std::min<int64_t>(z, cap[g]), z - deepest * 4);
            t.out(0)[o] = (int32_t)z;
            t.out(1)[o] = water[g];
            t.out(2)[o] = h[in] - (int32_t)z;
        }
}

inline Layer CreekLayer(int cell) {
    Layer l; l.name = cell == 2 ? "creek2" : "creek5"; l.cell = cell; l.cpu = Creek;
    l.smooth = 4; l.halo = (110 + cell - 1) / cell; // m: two tree links and the reach
    l.in = { "height", "area", "down", "lake" };
    for (const char* n : kColumnName) l.in.push_back(n);
    l.nearest = { "area", "down" };
    l.out = { { "height", "mm" }, { "creek", "mm to the water's edge" }, { "draw", "mm cut" } };
    l.settings = { { "head", 12 }, { "max_area", 1000 }, { "wet", 60 }, { "depth_mm", 2200 }, { "bend", 7 } };
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_CREEK_H

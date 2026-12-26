#ifndef STACK_LAYERS_COURSE_H
#define STACK_LAYERS_COURSE_H

// (#2516 new stack, board 11821) The 25 m rivers as curves. The grid solve stays; its river chains are smoothed (the 0 and
// 45 degree pieces go), bent by a vector noise (wide bends on flat floors, hardly any on steep ones) and the channel, banks
// and valley floor are cut along the curve on the 10 m ground. A node reads only river nodes within the halo, so it is a
// TILE layer: what a basin gives alone, it gives in the whole. Switch: stacksim --course, RAYLIBGAME_STACK_COURSE=1.
#include <array>
#include "layers_mesh.h"

namespace stack {

// Inputs: height (10 m), area and down of rivers25 (nearest node), lake. Settings: bend (m, on flat floors), wave (m),
// min_area (1000 m2). Outputs: height mm, water mm (distance to the channel's edge, below 0 in the water).
inline void Course(const Tile& t) {
    const int H = t.halo, S = t.stride, W = t.w + 2 * H, D = t.h + 2 * H;
    const int c = t.cell;            // 10
    const int pc = 25;               // the rivers' cell
    const int64_t bend = t.set[0], wave = t.set[1], least = t.set[2];
    const int64_t x0 = (t.i0 - H) * c, y0 = (t.j0 - H) * c;
    const int32_t *h = t.inputs[0], *area = t.inputs[1], *down = t.inputs[2], *lake = t.inputs[3];
    // the 25 m nodes this tile can see
    const int64_t I0 = FloorDiv(x0 + pc - 1, pc), J0 = FloorDiv(y0 + pc - 1, pc);
    const int NW = (int)(FloorDiv(x0 + (int64_t)(W - 1) * c, pc) - I0 + 1), ND = (int)(FloorDiv(y0 + (int64_t)(D - 1) * c, pc) - J0 + 1);
    const size_t M = (size_t)NW * ND;
    std::vector<int32_t> na(M), next(M, -1), donor(M, -1), nz(M);
    std::vector<uint8_t> river(M, 0);
    auto at10 = [&](int n) { // the 10 m node nearest to 25 m node n
        const int64_t x = FloorDiv((I0 + n % NW) * pc - x0 + c / 2, c), y = FloorDiv((J0 + n / NW) * pc - y0 + c / 2, c);
        return (size_t)std::clamp<int64_t>(y, 0, D - 1) * S + (size_t)std::clamp<int64_t>(x, 0, W - 1);
    };
    for (size_t n = 0; n < M; ++n) {
        const size_t g = at10((int)n);
        na[n] = area[g]; nz[n] = h[g];
        river[n] = area[g] >= least && down[g] >= 0 && h[g] > 0;
    }
    for (size_t n = 0; n < M; ++n) {
        const int32_t d = down[at10((int)n)];
        if (d < 0 || na[n] < least) continue;
        const int x = (int)(n % NW) + d % 3 - 1, y = (int)(n / NW) + d / 3 - 1;
        if (x >= 0 && y >= 0 && x < NW && y < ND) next[n] = y * NW + x;
    }
    for (size_t n = 0; n < M; ++n) { // the largest river into each node (ties: the lowest index)
        const int32_t r = next[n];
        if (r >= 0 && (donor[r] < 0 || na[n] > na[donor[r]])) donor[r] = (int32_t)n;
    }
    // each river node's place on the curve (dm) and level (mm): the chain's weighted mean, the same number of nodes each way,
    // then moved by the noise
    struct Spot { int64_t x = 0, y = 0; int32_t z = 0; bool set = false; };
    std::vector<Spot> spot(M);
    constexpr int R = 6, SL = 3;
    auto place = [&](int32_t n) -> const Spot& {
        Spot& s = spot[n];
        if (s.set) return s;
        std::array<int32_t, R> up, dn;
        int nu = 0, nd = 0;
        for (int32_t q = donor[n]; nu < R && q >= 0; q = donor[q]) up[nu++] = q;
        for (int32_t q = next[n]; nd < R && q >= 0; q = next[q]) dn[nd++] = q;
        const int r = std::min(nu, nd);
        int64_t sx = 0, sy = 0, sz = 0, sw = 0;
        auto add = [&](int32_t q, int64_t w) { sx += (I0 + q % NW) * pc * 10 * w; sy += (J0 + q / NW) * pc * 10 * w; sz += (int64_t)nz[q] * w; sw += w; };
        add(n, R + 1);
        for (int k = 0; k < r; ++k) { add(up[k], R - k); add(dn[k], R - k); }
        s.x = FloorDiv(sx, sw); s.y = FloorDiv(sy, sw); s.z = (int32_t)FloorDiv(sz, sw);
        // fall of the river round here, permille
        int32_t a = n, b = n; int steps = 0;
        for (int k = 0; k < SL && donor[a] >= 0; ++k, ++steps) a = donor[a];
        for (int k = 0; k < SL && next[b] >= 0; ++k, ++steps) b = next[b];
        const int64_t fall = std::max<int64_t>(0, (int64_t)nz[a] - nz[b]) / std::max(1, steps * pc * 6 / 5);
        const int64_t flat = std::clamp<int64_t>(80 - fall, 0, 70) + 10; // 80 at no fall, 10 from 70 permille
        const int64_t amp = bend * 10 * flat / 80; // dm
        const int64_t mx = s.x / 10, my = s.y / 10;
        s.x += amp * (TurnedNoise(mx, my, wave, t.seed + 0xC0, 1) + TurnedNoise(mx, my, wave * 2 / 5, t.seed + 0xC1, 3) / 4) / 32768;
        s.y += amp * (TurnedNoise(mx, my, wave, t.seed + 0xC2, 2) + TurnedNoise(mx, my, wave * 2 / 5, t.seed + 0xC3, 5) / 4) / 32768;
        s.set = true;
        return s;
    };
    // along every link: the nearest distance to the water's edge, and what the ground may be there
    // (board 11826) The floor is not one sheet: a low ground by the channel, a terrace a few metres up behind a ragged
    // scarp, and on it the dry beds the river left (its own curve, swung further out).
    const size_t N = (size_t)W * D;
    std::vector<int32_t> cap(N, INT32_MAX), fill(N, INT32_MAX), bed(N, INT32_MAX), water(N, 50000), old(N, INT32_MAX), edge(N, INT32_MAX);
    for (size_t g = 0; g < N; ++g) { // the ground's own raggedness, for the terrace scarps and the foot lines
        const int64_t px = x0 + (int64_t)(g % W) * c, py = y0 + (int64_t)(g / W) * c;
        edge[g] = TurnedNoise(px, py, 45, t.seed + 0xC6, 3) * 3 / 4 + TurnedNoise(px, py, 17, t.seed + 0xC7, 5) / 3;
    }
    constexpr int64_t reach = 100; // m
    for (size_t n = 0; n < M; ++n) {
        const int32_t r = next[n];
        if (!river[n] || r < 0) continue;
        const int32_t nodes[4] = { donor[n] >= 0 ? donor[n] : (int32_t)n, (int32_t)n, r, next[r] >= 0 ? next[r] : r };
        std::array<int64_t, 4> x, y;
        for (int k = 0; k < 4; ++k) { const Spot& s = place(nodes[k]); x[k] = s.x; y[k] = s.y; }
        const int64_t za = spot[n].z, zb = std::min<int64_t>(spot[r].z, za);
        const int64_t root = (int64_t)Isqrt((uint64_t)na[n]); // of 1000 m2: km2^0.5 = root / 31.6
        const int64_t half = std::max<int64_t>(70, root);                 // dm: at least 14 m wide, or the 10 m ground breaks it up
        const int64_t depth = 600 + half * 10;                            // mm
        // the flat floor's width comes and goes along the river, and is narrow where it falls fast
            const int64_t vary = 32768 + TurnedNoise(x[1] / 10, y[1] / 10, 170, t.seed + 0xC4, 6) * 3 / 4;
            const int64_t floor = half + 40 + (40 + std::min<int64_t>(350, root * 3)) * std::max<int64_t>(0, vary) / 32768; // dm
        // the terrace starts this far out (dm), and is this high (mm); none on a narrow floor
        const int64_t low = half + (floor - half) * std::clamp<int64_t>(16384 + TurnedNoise(x[2] / 10, y[2] / 10, 110, t.seed + 0xC5, 1), 4096, 28672) / 32768;
        const int64_t rise = floor - half < 120 ? 0 : 2800 + TurnedNoise(x[1] / 10, y[1] / 10, 260, t.seed + 0xC8, 4) * 1500 / 32768;
        constexpr int parts = 3;
        int64_t ax = x[1], ay = y[1];
        for (int p = 1; p <= parts; ++p) {
            int64_t bx, by; RoundedPoint(x, y, p, parts, bx, by);
            const int64_t z = za + (zb - za) * (2 * p - 1) / (2 * parts);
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
                    water[g] = (int32_t)std::min<int64_t>(water[g], (d - half) * 100);
                    const int64_t dr = d + (int64_t)edge[g] * 90 / 32768; // dm: the foot of the valley side is ragged
                    const int64_t over = std::max<int64_t>(0, dr - floor), far = std::max<int64_t>(0, d - 600);
                    const int64_t step = std::clamp<int64_t>((dr - low) * 80, 0, rise); // a scarp 4 in 5
                    const int64_t may = z + 800 + step + over * 45 + far * far * 100 / 800; // mm, no cut at `reach`
                    cap[g] = (int32_t)std::min<int64_t>(cap[g], may);
                    if (dr < floor) fill[g] = (int32_t)std::min<int64_t>(fill[g], z + 800 + step);
                    if (d < half) bed[g] = (int32_t)std::min<int64_t>(bed[g], z - depth * (half * half - d * d) / (half * half));
                }
            ax = bx; ay = by;
        }
        // an old bed: this link swung out by a slower noise, where the floor is wide, and only here and there
        if (floor - half < 100) continue;
        int64_t ox[2], oy[2];
        for (int e = 0; e < 2; ++e) {
            const Spot& s = spot[e ? r : (int32_t)n];
            ox[e] = s.x + floor * 2 * TurnedNoise(s.x / 10, s.y / 10, 90, t.seed + 0xC9, 2) / 32768;
            oy[e] = s.y + floor * 2 * TurnedNoise(s.x / 10, s.y / 10, 90, t.seed + 0xCA, 5) / 32768;
        }
        if (TurnedNoise(x[1] / 10, y[1] / 10, 140, t.seed + 0xCB, 7) < 0) continue;
        const int64_t wide = std::max<int64_t>(80, half * 3 / 4), vx = ox[1] - ox[0], vy = oy[1] - oy[0], len2 = std::max<int64_t>(1, vx * vx + vy * vy);
        const int64_t i1 = std::max<int64_t>(0, FloorDiv(std::min(ox[0], ox[1]) - wide - x0 * 10, c * 10)), i2 = std::min<int64_t>(W - 1, FloorDiv(std::max(ox[0], ox[1]) + wide - x0 * 10, c * 10) + 1);
        const int64_t j1 = std::max<int64_t>(0, FloorDiv(std::min(oy[0], oy[1]) - wide - y0 * 10, c * 10)), j2 = std::min<int64_t>(D - 1, FloorDiv(std::max(oy[0], oy[1]) + wide - y0 * 10, c * 10) + 1);
        for (int64_t j = j1; j <= j2; ++j)
            for (int64_t i = i1; i <= i2; ++i) {
                const int64_t px = (x0 + i * c) * 10 - ox[0], py = (y0 + j * c) * 10 - oy[0];
                const int64_t u = std::clamp<int64_t>(px * vx + py * vy, 0, len2);
                const int64_t qx = px - vx * u / len2, qy = py - vy * u / len2, d2 = qx * qx + qy * qy;
                if (d2 >= wide * wide) continue;
                const int32_t deep = (int32_t)(1400 * (wide * wide - d2) / (wide * wide)); // mm
                const size_t g = (size_t)j * W + i;
                old[g] = old[g] == INT32_MAX ? deep : std::max(old[g], deep);
            }
    }
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t g = (size_t)(y + H) * W + x + H, in = (size_t)(y + H) * S + x + H;
            int64_t z = h[in];
            if (lake[in] < 500 && z > 0) {
                if (fill[g] != INT32_MAX && z < fill[g]) z = std::min<int64_t>(fill[g], z + 4000); // the old groove
                z = std::min<int64_t>({ z, cap[g], bed[g] });
                if (old[g] != INT32_MAX && fill[g] != INT32_MAX && water[g] > 3000 && z <= (int64_t)fill[g] + 1500) z -= old[g];
            }
            t.out(0)[y * t.w + x] = (int32_t)z;
            t.out(1)[y * t.w + x] = water[g];
        }
}

inline Layer CourseLayer() {
    Layer l; l.name = "course10"; l.version = 2; l.cell = 10; l.halo = 56; l.cpu = Course;
    l.in = { "height", "area", "down", "lake" };
    l.nearest = { "area", "down" };
    l.out = { { "height", "mm" }, { "water", "mm to the channel's edge" } };
    l.settings = { { "bend", 45 }, { "wave", 220 }, { "min_area", 1000 } }; // below it: layers_creek.h
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_COURSE_H

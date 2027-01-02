#ifndef STACK_LAYERS_COURSE_H
#define STACK_LAYERS_COURSE_H

// (#2516 new stack, board 11821) The 25 m rivers as curves. The grid solve stays; its river chains are smoothed (the 0 and
// 45 degree pieces go) and bent by a vector noise and by meander waves. This layer cuts the WET CHANNEL along that curve and
// nothing else (user 12-26: no drawn landforms): the bed, and banks rising from the water's edge at the slope the rock holds
// until they meet the ground that is there (where the ground lies under the water's level, the bed goes under the ground).
// Ground is only ever lowered, so there is no dyke, floor, terrace, bar or oxbow;
// those must come from a process. A node reads only river nodes within the halo, so it is a TILE layer: what a basin gives
// alone, it gives in the whole. Switch: stacksim --course, RAYLIBGAME_STACK_COURSE=1.
#include <array>
#include <cstdio>
#include <cstdlib>
#include <string>
#include "layers_meander.h"
#include "layers_mesh.h"
#include "layers_valley.h"
#include "river_width.h"

namespace stack {

// Inputs: height (10 m), area and down of rivers25 (nearest node), lake, the rock column. Settings: bend (m, on flat ground),
// wave (m), min_area (1000 m2), meander (percent), width (1: river_width.h; 0: the old rule). Outputs: height mm, water mm (distance to
// the channel's edge, below 0 in the water), deep mm.
inline void Course(const Tile& t) {
    const int H = t.halo, S = t.stride, W = t.w + 2 * H, D = t.h + 2 * H;
    const int c = t.cell;            // 10
    const int pc = 25;               // the rivers' cell
    const int64_t bend = t.set[0], wave = t.set[1], least = t.set[2], loops = t.set[3]; const bool byFall = t.set[4] != 0;
    const int64_t x0 = (t.i0 - H) * c, y0 = (t.j0 - H) * c;
    const int32_t *h = t.inputs[0], *area = t.inputs[1], *down = t.inputs[2], *lake = t.inputs[3];
    Columns rock;
    for (int k = 0; k < kColumnFields; ++k) rock.f[k] = t.inputs[4 + k];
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
        river[n] = area[g] >= least && down[g] >= 0; // the sea drains nowhere; a hollow under 0 m inland does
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
    // The channel at a river node: half its width (dm) and its depth (mm), by the flow and the fall round here: over the levels it is
    // drawn with, 10 nodes each way, near ones counting more, so the width does not swing from node to node. A lake ends the look.
    struct Shape { int64_t half = 0, deep = 0; };
    std::vector<Shape> shape(byFall ? M : 0);
    auto shapeAt = [&](int32_t n) -> Shape {
        if (!byFall) { const int64_t half = RiverShape::OldHalf(na[n]); return { half, RiverShape::OldDepth(half) }; }
        Shape& s = shape[n];
        if (s.half) return s;
        constexpr int F = 10;
        int64_t drop = 0, len = 0;
        for (int way = 0; way < 2; ++way)
            for (int32_t q = n, k = 0; k < F; ++k) {
                const int32_t o = way ? next[q] : donor[q];
                if (o < 0 || lake[at10(o)] >= 500) break;
                const int64_t dz = way ? (int64_t)place(q).z - place(o).z : (int64_t)place(o).z - place(q).z;
                drop += dz * (F - k); len += (q % NW != o % NW && q / NW != o / NW ? 35 : 25) * (F - k); q = o;
            }
        const int64_t asks = RiverShape::Asks(na[n], len ? std::max<int64_t>(0, drop) * 1000 / len : 6000);
        s.half = RiverShape::Half(asks); s.deep = RiverShape::Depth(s.half, asks);
        return s;
    };
    // (#6809 path probe, print only, never merge) RAYLIBGAME_PROBE6809=<dir>: what this tile's core lays, for path6809.py.
    FILE* probe = nullptr;
    if (const char* dir = getenv("RAYLIBGAME_PROBE6809"))
        probe = fopen((std::string(dir) + "/t_" + std::to_string(t.i0) + "_" + std::to_string(t.j0) + ".txt").c_str(), "w");
    auto owned = [&](int32_t n) {
        const int64_t x = (I0 + n % NW) * pc, y = (J0 + n / NW) * pc;
        return x >= (int64_t)t.i0 * c && x < (int64_t)(t.i0 + t.w) * c && y >= (int64_t)t.j0 * c && y < (int64_t)(t.j0 + t.h) * c;
    };
    auto nearPlace = [&](int64_t x, int64_t y) { // the point cuts of seed 42, m
        for (const auto& q : { std::pair<int64_t, int64_t>{ 15768, 12300 }, { 22330, 10763 }, { 17900, 23290 } })
            if ((x - q.first) * (x - q.first) + (y - q.second) * (y - q.second) <= 130 * 130) return true;
        return false;
    };
    struct Won { int64_t z = 0, half = 0, depth = 0, d = 0; };
    std::vector<Won> won;
    // along every link: the nearest distance to the water's edge, the channel's bed, and how high its banks may stand
    const size_t N = (size_t)W * D;
    std::vector<int32_t> cap(N, INT32_MAX), bed(N, INT32_MAX), water(N, 50000), stand(N, 0), sink(N, 0);
    // the slope the rock at node g holds, permille (as layers_valley.h: 610 in shale to 2300 in the hardest)
    auto holds = [&](size_t g) -> int64_t {
        if (!stand[g]) {
            const int64_t px = x0 + (int64_t)(g % W) * c, py = y0 + (int64_t)(g / W) * c;
            stand[g] = 450 + BedHard(rock.at(g), h[g], c, BedAt(px, py, t.seed)) * 16 / 10;
        }
        return stand[g];
    };
    constexpr int64_t reach = 100; // m
    // every ground node within `far` dm of the piece a-b (dm): its index and distance
    auto along = [&](int64_t ax, int64_t ay, int64_t bx, int64_t by, int64_t far, auto&& fn) {
        const int64_t vx = bx - ax, vy = by - ay, len2 = std::max<int64_t>(1, vx * vx + vy * vy);
        const int64_t i1 = std::max<int64_t>(0, FloorDiv(std::min(ax, bx) - far - x0 * 10, c * 10)), i2 = std::min<int64_t>(W - 1, FloorDiv(std::max(ax, bx) + far - x0 * 10, c * 10) + 1);
        const int64_t j1 = std::max<int64_t>(0, FloorDiv(std::min(ay, by) - far - y0 * 10, c * 10)), j2 = std::min<int64_t>(D - 1, FloorDiv(std::max(ay, by) + far - y0 * 10, c * 10) + 1);
        for (int64_t j = j1; j <= j2; ++j)
            for (int64_t i = i1; i <= i2; ++i) {
                const int64_t px = (x0 + i * c) * 10 - ax, py = (y0 + j * c) * 10 - ay;
                const int64_t u = std::clamp<int64_t>(px * vx + py * vy, 0, len2);
                const int64_t qx = px - vx * u / len2, qy = py - vy * u / len2, d2 = qx * qx + qy * qy;
                if (d2 > far * far) continue;
                fn((size_t)j * W + i, (int64_t)Root40(d2));
            }
    };
    // One piece of a river: the channel and its banks. z: the water, mm; half: half its width, dm; depth: in the middle, mm.
    if (probe) won.resize(N);
    auto piece = [&](int64_t ax, int64_t ay, int64_t bx, int64_t by, int64_t z, int64_t half, int64_t depth) {
        along(ax, ay, bx, by, reach * 10, [&](size_t g, int64_t d) {
            water[g] = (int32_t)std::min<int64_t>(water[g], (d - half) * 100);
            if (d < half) {
                const int64_t under = depth * ((half * half - d * d) * 1024 / (half * half)) / 1024;
                if (probe && z - under < bed[g]) won[g] = { z, half, depth, d };
                bed[g] = (int32_t)std::min<int64_t>(bed[g], z - under);
                sink[g] = (int32_t)std::max<int64_t>(sink[g], under); // and as far under the ground, where that lies lower
                return;
            }
            const int64_t far = std::max<int64_t>(0, d - 600); // no step at `reach`
            const int64_t base = z + far * far * 100 / 800;
            if (base + (d - half) * 61 >= h[g]) return; // even the softest rock's bank (610 permille) is above the ground
            cap[g] = (int32_t)std::min<int64_t>(cap[g], base + (d - half) * holds(g) / 10);
        });
    };

    // (board 11878) Meanders. A chain is split at anchors: confluences (they never move) and nodes that are the lowest of a
    // hash among their 7 neighbours up and down. Between two anchors, where the fall is gentle and the floor wide, bends of
    // 12 widths are laid over the course: each wave by how far low ground lets it swing.
    constexpr int K = 6, Lmax = 22;
    std::vector<int32_t> joins(M, 0);
    for (size_t n = 0; n < M; ++n) if (river[n] && next[n] >= 0) ++joins[next[n]];
    std::vector<int8_t> anchored(M, -1);
    auto key = [&](int32_t n) { return Hash32(t.seed ^ 0xD0DAull ^ ((uint64_t)(uint32_t)(I0 + n % NW) * 0x8da6b343u) ^ ((uint64_t)(uint32_t)(J0 + n / NW) << 32)); };
    auto anchor = [&](int32_t n) {
        if (anchored[n] < 0) {
            bool is = joins[n] > 1 || donor[n] < 0 || !river[donor[n]] || next[n] < 0;
            if (!is) {
                const uint32_t mine = key(n);
                is = true;
                for (int32_t q = donor[n], k = 0; is && k < K && q >= 0 && river[q]; q = donor[q], ++k) is = mine < key(q);
                for (int32_t q = next[n], k = 0; is && k < K && q >= 0; q = next[q], ++k) is = mine < key(q);
            }
            anchored[n] = is;
        }
        return anchored[n] != 0;
    };
    std::vector<uint8_t> done(M, 0), looped(M, 0); // by anchor: seen; by node: its link is drawn by the loops
    std::vector<int32_t> run;
    auto meander = [&](int32_t a) {
        done[a] = 1;
        run.assign(1, a);
        for (int32_t q = a; (int)run.size() <= Lmax;) {
            const int32_t r = next[q];
            if (r < 0 || !river[q] || donor[r] != q) return; // a side stream into a larger one, or the end
            run.push_back(r); q = r;
            if (anchor(q)) break;
        }
        const int L = (int)run.size() - 1;
        if (L < 3 || !anchor(run[L])) return;
        std::array<int64_t, Lmax + 1> sx, sy;
        int64_t len = 0; // dm
        for (int k = 0; k <= L; ++k) {
            const Spot& s = place(run[k]); sx[k] = s.x; sy[k] = s.y;
            if (k) len += (int64_t)Isqrt((uint64_t)((sx[k] - sx[k - 1]) * (sx[k] - sx[k - 1]) + (sy[k] - sy[k - 1]) * (sy[k] - sy[k - 1])));
        }
        const int32_t mid = run[L / 2];
        const int64_t za = spot[a].z, zb = std::min<int64_t>(spot[run[L]].z, za);
        const int64_t fall = (za - zb) * 10 / std::max<int64_t>(1, len); // permille
        const int64_t half = shapeAt(mid).half, lambda = 12 * half; // dm: one hump, 6 widths; humps alternate, so a meander is 12 widths
        const int64_t cx = sx[L] - sx[0], cy = sy[L] - sy[0], chord = std::max<int64_t>(1, (int64_t)Isqrt((uint64_t)(cx * cx + cy * cy)));
        if (fall > 14 || chord * 3 < lambda * 2 || na[mid] < least) return;
        const int waves = (int)std::max<int64_t>(1, (len + lambda / 2) / lambda);
        const int64_t wl = chord / waves; // the loops' length along the chord
        if (wl * 3 > lambda * 4) return;
        auto base = [&](int64_t p, int64_t all, int64_t& bx, int64_t& by) { // the course at p of `all` along it
            const int64_t at = p * L * 1024 / all; const int k = (int)std::min<int64_t>(at / 1024, L - 1); const int64_t f = at - k * 1024;
            bx = sx[k] + (sx[k + 1] - sx[k]) * f / 1024; by = sy[k] + (sy[k + 1] - sy[k]) * f / 1024;
        };
        const uint32_t who = key(a);
        const int flip = (who >> 5) & 1 ? 1 : -1;
        const int rows = waves * MeanderWave::kSteps;
        // a point of wave w (its step i) with the swing `v`
        auto at = [&](int w, int i, const MeanderWave& v, int64_t& px, int64_t& py) {
            base((int64_t)w * MeanderWave::kSteps + i, rows, px, py);
            const int64_t dx = v.x[i] * wl / v.x[MeanderWave::kSteps] - (int64_t)i * wl / MeanderWave::kSteps, dy = flip * (w & 1 ? -1 : 1) * v.y[i] * wl / v.x[MeanderWave::kSteps];
            px += (dx * cx - dy * cy) / chord; py += (dx * cy + dy * cx) / chord;
        };
        // is the wave on floor all the way: ground no higher than `room` over the river, no other river, no lake
        auto fits = [&](int w, const MeanderWave& v, int64_t room) {
            for (int i = 2; i <= MeanderWave::kSteps - 2; i += 2) {
                int64_t px, py, bx, by; at(w, i, v, px, py); base((int64_t)w * MeanderWave::kSteps + i, rows, bx, by);
                if (std::abs(px - bx) + std::abs(py - by) < 3 * half) continue;
                const int64_t z = za + (zb - za) * (w * MeanderWave::kSteps + i) / rows;
                const int64_t gi = FloorDiv(px - x0 * 10 + c * 5, c * 10), gj = FloorDiv(py - y0 * 10 + c * 5, c * 10);
                if (gi < 0 || gj < 0 || gi >= W || gj >= D) return false;
                const size_t g = (size_t)gj * S + gi;
                if (h[g] > z + room || h[g] <= 0 || lake[g] >= 500) return false;
                const int64_t ni = FloorDiv(px / 10 + pc / 2, pc) - I0, nj = FloorDiv(py / 10 + pc / 2, pc) - J0;
                for (int64_t v2 = nj - 2; v2 <= nj + 2; ++v2)
                    for (int64_t u = ni - 2; u <= ni + 2; ++u) {
                        if (u < 0 || v2 < 0 || u >= NW || v2 >= ND) continue;
                        const int32_t q = (int32_t)(v2 * NW + u);
                        if (!river[q]) continue;
                        bool mine = false;
                        for (int k = 0; k <= L && !mine; ++k) mine = std::abs(run[k] % NW - q % NW) <= 2 && std::abs(run[k] / NW - q / NW) <= 2;
                        if (!mine) return false;
                    }
            }
            return true;
        };
        std::array<int, 16> omega{};
        const int count = std::min(waves, 16);
        int any = 0;
        if (waves > 16) return;
        const int64_t most = fall <= 7 ? 100 : (14 - fall) * 100 / 7; // percent of the full swing
        for (int w = 0; w < count; ++w) {
            const uint32_t dice = Hash32(who + 977u * w);
            const int top = (int)((230 + (dice >> 8) % 60) * loops / 100 * most / 100); // 1024 a turn: 1.4 to 1.8 rad
            for (int om = top; om >= 90 && !omega[w]; om = om * 3 / 4)
                if (fits(w, MeanderWave(om), 3000)) omega[w] = om;
            any += omega[w] > 0;
        }
        if (!any) return;
        for (int k = 0; k < L; ++k) looped[run[k]] = 1;
        for (int w = 0; w < count; ++w) {
            const MeanderWave now(omega[w]);
            int64_t ax, ay; at(w, 0, now, ax, ay);
            const Shape whole = shapeAt(mid);
            for (int i = 1; i <= MeanderWave::kSteps; ++i) {
                int64_t bx, by; at(w, i, now, bx, by);
                Shape s = whole;
                if (byFall) { // between the nodes' own
                    const int64_t p = ((int64_t)w * MeanderWave::kSteps + i) * L * 1024 / rows; const int k = (int)std::min<int64_t>(p / 1024, L - 1); const int64_t f = p - k * 1024;
                    const Shape u = shapeAt(run[k]), v = k + 1 < L || donor[run[L]] == run[L - 1] ? shapeAt(run[k + 1]) : u;
                    s = { u.half + (v.half - u.half) * f / 1024, u.deep + (v.deep - u.deep) * f / 1024 };
                }
                piece(ax, ay, bx, by, za + (zb - za) * (w * MeanderWave::kSteps + i) / rows, s.half, s.deep);
                if (probe && owned(a)) fprintf(probe, "P 1 %lld %lld %lld %lld %lld\n", (long long)ax, (long long)ay, (long long)bx, (long long)by, (long long)s.half);
                ax = bx; ay = by;
            }
        }
    };
    if (loops > 0)
        for (size_t n = 0; n < M; ++n) {
            if (!river[n]) continue;
            int32_t a = (int32_t)n;
            for (int k = 0; k < Lmax && !anchor(a); ++k) a = donor[a];
            if (anchor(a) && !done[a]) meander(a);
        }
    for (size_t n = 0; n < M; ++n) {
        const int32_t r = next[n];
        if (!river[n] || r < 0 || looped[n]) continue;
        const int32_t nodes[4] = { donor[n] >= 0 ? donor[n] : (int32_t)n, (int32_t)n, r, next[r] >= 0 ? next[r] : r };
        std::array<int64_t, 4> x, y;
        for (int k = 0; k < 4; ++k) { const Spot& s = place(nodes[k]); x[k] = s.x; y[k] = s.y; }
        const int64_t za = spot[n].z, zb = std::min<int64_t>(spot[r].z, za);
        const Shape s0 = shapeAt((int32_t)n), s1 = byFall && donor[r] == (int32_t)n ? shapeAt(r) : s0; // a side stream keeps its own to the end
        constexpr int parts = 3;
        int64_t ax = x[1], ay = y[1];
        for (int p = 1; p <= parts; ++p) {
            int64_t bx, by; RoundedPoint(x, y, p, parts, bx, by);
            piece(ax, ay, bx, by, za + (zb - za) * (2 * p - 1) / (2 * parts), s0.half + (s1.half - s0.half) * (2 * p - 1) / (2 * parts), s0.deep + (s1.deep - s0.deep) * (2 * p - 1) / (2 * parts));
            if (probe && owned((int32_t)n) && river[r]) fprintf(probe, "P 0 %lld %lld %lld %lld %lld\n", (long long)ax, (long long)ay, (long long)bx, (long long)by, (long long)s0.half);
            ax = bx; ay = by;
        }
    }
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t g = (size_t)(y + H) * W + x + H, in = (size_t)(y + H) * S + x + H, o = (size_t)y * t.w + x;
            int64_t z = h[in];
            if (lake[in] < 500 && z > 0) z = std::min<int64_t>({ z - sink[g], cap[g], bed[g] });
            t.out(0)[o] = (int32_t)z;
            t.out(1)[o] = water[g];
            t.out(2)[o] = 0; // no oxbows: kept for the exporter
            t.out(3)[o] = 0;
            t.out(4)[o] = water[g] >= 0 ? 0 : byFall ? std::max<int32_t>(sink[g], (int32_t)RiverShape::kLeastDepth) : 700; // the old stand-in: near its edge the water stands about so high
            const int64_t mx = (t.i0 + x) * c, my = (t.j0 + y) * c;
            if (probe && nearPlace(mx, my))
                fprintf(probe, "G %lld %lld %d %d %d %d %d %d %d %lld %lld %lld %lld\n", (long long)mx, (long long)my, h[in], (int32_t)z, lake[in], water[g], sink[g], cap[g], bed[g],
                        (long long)won[g].z, (long long)won[g].half, (long long)won[g].depth, (long long)won[g].d);
        }
    if (probe) {
        for (size_t n = 0; n < M; ++n) {
            if (!river[n] || !owned((int32_t)n)) continue;
            const Spot s = place((int32_t)n);
            const Shape w = shapeAt((int32_t)n);
            const int32_t r = next[n];
            fprintf(probe, "N %lld %lld %lld %lld %d %lld %lld %d %d %lld %lld %d %d %d\n", (long long)(I0 + (int)(n % NW)), (long long)(J0 + (int)(n / NW)),
                    (long long)(r >= 0 ? I0 + r % NW : -1), (long long)(r >= 0 ? J0 + r / NW : -1), na[n], (long long)s.x, (long long)s.y, (int)anchor((int32_t)n),
                    lake[at10((int)n)], (long long)w.half, (long long)w.deep, s.z, nz[n], (int)looped[n]);
        }
        fclose(probe);
    }
}

inline Layer CourseLayer() {
    Layer l; l.name = "course10"; l.version = 9; l.cell = 10; l.halo = 150; l.cpu = Course;
    l.in = { "height", "area", "down", "lake" };
    for (const char* n : kColumnName) l.in.push_back(n);
    l.nearest = { "area", "down" };
    l.out = { { "height", "mm" }, { "water", "mm to the channel's edge" }, { "still", "0 (no oxbows)" }, { "marsh", "0" }, { "deep", "mm of water over the bed" } };
    l.settings = { { "bend", 45 }, { "wave", 220 }, { "min_area", 1000 }, { "meander", 100 }, { "width", RiverWidth() } }; // below it: layers_creek.h
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_COURSE_H

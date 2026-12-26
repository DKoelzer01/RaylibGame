#ifndef STACK_LAYERS_COURSE_H
#define STACK_LAYERS_COURSE_H

// (#2516 new stack, board 11821) The 25 m rivers as curves. The grid solve stays; its river chains are smoothed (the 0 and
// 45 degree pieces go), bent by a vector noise (wide bends on flat floors, hardly any on steep ones) and the channel, banks
// and valley floor are cut along the curve on the 10 m ground. A node reads only river nodes within the halo, so it is a
// TILE layer: what a basin gives alone, it gives in the whole. Switch: stacksim --course, RAYLIBGAME_STACK_COURSE=1.
#include <array>
#include "layers_meander.h"
#include "layers_mesh.h"

namespace stack {

// Inputs: height (10 m), area and down of rivers25 (nearest node), lake. Settings: bend (m, on flat floors), wave (m),
// min_area (1000 m2). Outputs: height mm, water mm (distance to the channel's edge, below 0 in the water).
inline void Course(const Tile& t) {
    const int H = t.halo, S = t.stride, W = t.w + 2 * H, D = t.h + 2 * H;
    const int c = t.cell;            // 10
    const int pc = 25;               // the rivers' cell
    const int64_t bend = t.set[0], wave = t.set[1], least = t.set[2], loops = t.set[3];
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
    std::vector<int32_t> still(N, 0), pond(N, INT32_MAX), rim(N, INT32_MIN), marsh(N, 0);
    for (size_t g = 0; g < N; ++g) { // the ground's own raggedness, for the terrace scarps and the foot lines
        const int64_t px = x0 + (int64_t)(g % W) * c, py = y0 + (int64_t)(g / W) * c;
        edge[g] = TurnedNoise(px, py, 70, t.seed + 0xC6, 3);
    }
    constexpr int64_t reach = 100; // m
    // every ground node within `far` dm of the piece a-b (dm): its index, distance and side (+1 left of the flow)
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
                fn((size_t)j * W + i, (int64_t)Root40(d2), vx * qy - vy * qx >= 0 ? 1 : -1);
            }
    };
    // One piece of a river: channel, banks and floor. z mm; half, floor, low in dm; rise mm. turn: -1024..1024, how hard
    // and which way (+ left) a meander bends here: a gentle bar inside, a cut bank outside. walls: an incised loop.
    struct Cross { int64_t half, floor, low, rise, depth; };
    auto piece = [&](int64_t ax, int64_t ay, int64_t bx, int64_t by, int64_t z, const Cross& k, int64_t turn, bool walls) {
        along(ax, ay, bx, by, reach * 10, [&](size_t g, int64_t d, int side) {
            const int64_t half = k.half, floor = k.floor;
            const int64_t inner = turn * side; // > 0: inside of the bend
            water[g] = (int32_t)std::min<int64_t>(water[g], (d - half) * 100);
            const int64_t dr = d + (int64_t)edge[g] * 60 / 32768; // dm: the foot of the valley side is ragged
            const int64_t over = std::max<int64_t>(0, dr - floor), far = std::max<int64_t>(0, d - 600);
            const int64_t step = std::clamp<int64_t>((dr - k.low) * 35, 0, k.rise); // a scarp 1 in 3: the 10 m ground holds no steeper one
            int64_t may = z + 800 + step + over * (walls ? 160 : 45) + far * far * 100 / 800; // mm, no cut at `reach`
            if (inner > 200 && d > half && d < half + 200) may = std::min(may, z + 150 + (d - half) * 4); // point bar
            cap[g] = (int32_t)std::min<int64_t>(cap[g], may);
            if (dr < floor) fill[g] = (int32_t)std::min<int64_t>(fill[g], z + 800 + step);
            if (inner < -300 && d >= half && d < half + 110) rim[g] = std::max<int32_t>(rim[g], (int32_t)(z + 600 + -inner)); // cut bank
            if (d < half) {
                int64_t in = (half * half - d * d) * 1024 / (half * half);
                if (inner < -200) in = 1024 - (d * d * 1024 / (half * half)) * (d * d * 1024 / (half * half)) / 1024; // deep to the outer bank
                else if (inner > 200) in = (half - d) * 1024 / half;                                                // shelving
                bed[g] = (int32_t)std::min<int64_t>(bed[g], z - k.depth * in / 1024);
            }
        });
    };
    // a dry groove (old bed, scroll swale): depth mm at its middle
    auto groove = [&](int64_t ax, int64_t ay, int64_t bx, int64_t by, int64_t wide, int64_t depth) {
        along(ax, ay, bx, by, wide, [&](size_t g, int64_t d, int) {
            const int32_t deep = (int32_t)(depth * (wide * wide - d * d) / (wide * wide));
            old[g] = old[g] == INT32_MAX ? deep : std::max(old[g], deep);
        });
    };

    // (board 11878) Meanders. A chain is split at anchors: confluences (they never move) and nodes that are the lowest of a
    // hash among their 7 neighbours up and down. Between two anchors, where the fall is gentle and the floor wide, loops of
    // 12 widths are laid over the course: each wave by how far the floor lets it swing, some cut off into an oxbow.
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
        const int64_t root = (int64_t)Isqrt((uint64_t)na[mid]);
        const int64_t half = std::max<int64_t>(70, root), lambda = 24 * half; // dm: 12 widths
        const int64_t cx = sx[L] - sx[0], cy = sy[L] - sy[0], chord = std::max<int64_t>(1, (int64_t)Isqrt((uint64_t)(cx * cx + cy * cy)));
        if (getenv("MDBG")) fprintf(stderr, "seg fall %d len %d chord %d lambda %d\n", (int)fall, (int)len/10, (int)chord/10, (int)lambda/10);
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
        const int rows = waves * Wave::kSteps;
        // a point of wave w (its step i) with the swing `v`
        auto at = [&](int w, int i, const Wave& v, int64_t& px, int64_t& py) {
            base((int64_t)w * Wave::kSteps + i, rows, px, py);
            const int64_t dx = v.x[i] * wl / v.x[Wave::kSteps] - (int64_t)i * wl / Wave::kSteps, dy = flip * v.y[i] * wl / v.x[Wave::kSteps];
            px += (dx * cx - dy * cy) / chord; py += (dx * cy + dy * cx) / chord;
        };
        // is the wave on floor all the way: ground no higher than `room` over the river, no other river, no lake
        auto fits = [&](int w, const Wave& v, int64_t room) {
            for (int i = 2; i <= Wave::kSteps - 2; i += 2) {
                int64_t px, py, bx, by; at(w, i, v, px, py); base((int64_t)w * Wave::kSteps + i, rows, bx, by);
                if (std::abs(px - bx) + std::abs(py - by) < 3 * half) continue;
                const int64_t z = za + (zb - za) * (w * Wave::kSteps + i) / rows;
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
        // here and there the river was there first: its loops are cut down into ground that rose under it
        const bool first = TurnedNoise(spot[mid].x / 10, spot[mid].y / 10, 1500, t.seed + 0xD4, 3) > 6000;
        struct Loop { int omega = 0, old = 0; bool walls = false; };
        std::array<Loop, 8> loop;
        const int count = std::min(waves, 8);
        int any = 0;
        if (waves > 8) return;
        const int64_t most = fall <= 7 ? 100 : (14 - fall) * 100 / 7; // percent of the full swing
        for (int w = 0; w < count; ++w) {
            const uint32_t dice = Hash32(who + 977u * w);
            const int top = (int)((230 + (dice >> 8) % 60) * loops / 100 * most / 100); // 1024 a turn: 1.4 to 1.8 rad
            for (int om = top; om >= 90 && !loop[w].omega; om = om * 3 / 4)
                if (fits(w, Wave(om), 6000)) loop[w].omega = om;
            if (!loop[w].omega && first && top >= 200 && fits(w, Wave(180), 30000)) loop[w] = { 180, 0, true };
            if (!loop[w].walls && loop[w].omega >= 170 && dice % 3 == 0) loop[w] = { loop[w].omega / 4, loop[w].omega + 20, false };
            any += loop[w].omega > 0;
        }
        if (getenv("MDBG")) for (int w = 0; w < count; ++w) fprintf(stderr, "wave %d old %d walls %d at %lld %lld\n", loop[w].omega, loop[w].old, (int)loop[w].walls, (long long)sx[0]/10, (long long)sy[0]/10);
        if (!any) return;
        for (int k = 0; k < L; ++k) looped[run[k]] = 1;
        for (int w = 0; w < count; ++w) {
            const Loop& lp = loop[w];
            const Wave now(lp.omega);
            const uint32_t dice = Hash32(who + 977u * w);
            int64_t ax, ay; at(w, 0, now, ax, ay);
            for (int i = 1; i <= Wave::kSteps; ++i) {
                int64_t bx, by; at(w, i, now, bx, by);
                const int64_t z = za + (zb - za) * (w * Wave::kSteps + i) / rows;
                Cross k;
                k.half = half; k.depth = 600 + half * 10;
                const int64_t vary = 32768 + TurnedNoise(bx / 10, by / 10, 170, t.seed + 0xC4, 6) * 3 / 4;
                k.floor = half + 40 + (40 + std::min<int64_t>(350, root * 3)) * std::max<int64_t>(0, vary) / 32768;
                k.low = half + (k.floor - half) * std::clamp<int64_t>(16384 + TurnedNoise(bx / 10, by / 10, 110, t.seed + 0xC5, 1), 4096, 28672) / 32768;
                k.rise = lp.walls || k.floor - half < 120 ? 0 : 2800 + TurnedNoise(bx / 10, by / 10, 260, t.seed + 0xC8, 4) * 1500 / 32768;
                if (lp.walls) k.floor = half + 30;
                const int64_t turn = flip * now.turn(i) * std::min(lp.omega, 260) / 260; // -1024..1024
                piece(ax, ay, bx, by, z, k, turn, lp.walls);
                ax = bx; ay = by;
            }
            if (lp.walls) continue;
            // where the loop stood before: swales on the point bars
            for (int step = 1; step <= 2; ++step) {
                const int om = lp.old ? lp.old * (step + 1) / 4 : lp.omega * step / 3;
                if (om < 80) continue;
                const Wave was(om);
                int64_t px, py; at(w, 0, was, px, py);
                for (int i = 1; i <= Wave::kSteps; ++i) {
                    int64_t qx, qy; at(w, i, was, qx, qy);
                    groove(px, py, qx, qy, std::max<int64_t>(90, half * 3 / 5), 900);
                    px = qx; py = qy;
                }
            }
            if (!lp.old) continue;
            // the cut-off loop: open water or, silted up, marsh. It stands a little under the low ground by the river.
            const Wave was(lp.old);
            const bool wet = (dice >> 3) % 3 != 0;
            const int from = (dice >> 6) & 1 ? 2 : Wave::kSteps / 2 + 2, to = from + Wave::kSteps / 2 - 4;
            const int64_t level = za + (zb - za) * (w * Wave::kSteps + (from + to) / 2) / rows + 300;
            int64_t px, py; at(w, from, was, px, py);
            for (int i = from + 1; i <= to; ++i) {
                int64_t qx, qy; at(w, i, was, qx, qy);
                along(px, py, qx, qy, half + 200, [&](size_t g, int64_t d, int) {
                    if (d < half) {
                        const int32_t floorz = (int32_t)(level - (wet ? 300 + 1400 * (half * half - d * d) / (half * half) : 150));
                        pond[g] = std::min(pond[g], floorz);
                        still[g] = still[g] ? std::min<int32_t>(still[g], (int32_t)level) : (int32_t)level;
                        if (!wet) marsh[g] = 1;
                    } else {
                        rim[g] = std::max<int32_t>(rim[g], (int32_t)(level + 250));
                        cap[g] = (int32_t)std::min<int64_t>(cap[g], level + 500 + (d - half) * 45);
                    }
                });
                px = qx; py = qy;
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
        const int64_t root = (int64_t)Isqrt((uint64_t)na[n]); // of 1000 m2: km2^0.5 = root / 31.6
        Cross k;
        k.half = std::max<int64_t>(70, root);                 // dm: at least 14 m wide, or the 10 m ground breaks it up
        k.depth = 600 + k.half * 10;                          // mm
        // the flat floor's width comes and goes along the river, and is narrow where it falls fast
        const int64_t vary = 32768 + TurnedNoise(x[1] / 10, y[1] / 10, 170, t.seed + 0xC4, 6) * 3 / 4;
        k.floor = k.half + 40 + (40 + std::min<int64_t>(350, root * 3)) * std::max<int64_t>(0, vary) / 32768; // dm
        // the terrace starts this far out (dm), and is this high (mm); none on a narrow floor
        k.low = k.half + (k.floor - k.half) * std::clamp<int64_t>(16384 + TurnedNoise(x[2] / 10, y[2] / 10, 110, t.seed + 0xC5, 1), 4096, 28672) / 32768;
        k.rise = k.floor - k.half < 120 ? 0 : 2800 + TurnedNoise(x[1] / 10, y[1] / 10, 260, t.seed + 0xC8, 4) * 1500 / 32768;
        constexpr int parts = 3;
        int64_t ax = x[1], ay = y[1];
        for (int p = 1; p <= parts; ++p) {
            int64_t bx, by; RoundedPoint(x, y, p, parts, bx, by);
            piece(ax, ay, bx, by, za + (zb - za) * (2 * p - 1) / (2 * parts), k, 0, false);
            ax = bx; ay = by;
        }
        // an old bed: this link swung out by a slower noise, where the floor is wide, and only here and there. It leaves the
        // channel and comes back to it, fading as it goes (board 11968: no loose pieces).
        if (k.floor - k.half < 100) continue;
        int64_t ox[2], oy[2], fade[2];
        for (int e = 0; e < 2; ++e) {
            const Spot& s = spot[e ? r : (int32_t)n];
            fade[e] = std::clamp<int64_t>(TurnedNoise(s.x / 10, s.y / 10, 220, t.seed + 0xCB, 7), 0, 6000);
            ox[e] = s.x + k.floor * 2 * TurnedNoise(s.x / 10, s.y / 10, 90, t.seed + 0xC9, 2) / 32768 * fade[e] / 6000;
            oy[e] = s.y + k.floor * 2 * TurnedNoise(s.x / 10, s.y / 10, 90, t.seed + 0xCA, 5) / 32768 * fade[e] / 6000;
        }
        if (!fade[0] && !fade[1]) continue;
        groove(ox[0], oy[0], ox[1], oy[1], std::max<int64_t>(80, k.half * 3 / 4), 1400 * (fade[0] + fade[1]) / 12000);
    }
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t g = (size_t)(y + H) * W + x + H, in = (size_t)(y + H) * S + x + H;
            int64_t z = h[in];
            if (lake[in] < 500 && z > 0) {
                if (fill[g] != INT32_MAX && z < fill[g]) z = std::min<int64_t>(fill[g], z + 4000); // the old groove
                z = std::min<int64_t>({ z, cap[g], bed[g] });
                if (rim[g] != INT32_MIN && water[g] > 0 && pond[g] == INT32_MAX && z < rim[g]) z = std::min<int64_t>(rim[g], z + 4000);
                if (old[g] != INT32_MAX && fill[g] != INT32_MAX && water[g] > 3000 && z <= (int64_t)fill[g] + 1500) z -= old[g];
            }
            // an oxbow is plugged off from the channel
            const bool oxbow = pond[g] != INT32_MAX && water[g] > 6000 && lake[in] < 500 && h[in] > 0;
            if (oxbow) z = std::min<int64_t>(z, pond[g]);
            t.out(0)[y * t.w + x] = (int32_t)z;
            t.out(1)[y * t.w + x] = water[g];
            t.out(2)[y * t.w + x] = oxbow && z < still[g] ? still[g] : 0;
            t.out(3)[y * t.w + x] = oxbow ? marsh[g] : 0;
        }
}

inline Layer CourseLayer() {
    Layer l; l.name = "course10"; l.version = 4; l.cell = 10; l.halo = 150; l.cpu = Course;
    l.in = { "height", "area", "down", "lake" };
    l.nearest = { "area", "down" };
    l.out = { { "height", "mm" }, { "water", "mm to the channel's edge" }, { "still", "mm level of oxbow water or marsh, 0 none" }, { "marsh", "1 silted up" } };
    l.settings = { { "bend", 45 }, { "wave", 220 }, { "min_area", 1000 }, { "meander", 100 } }; // below it: layers_creek.h
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_COURSE_H

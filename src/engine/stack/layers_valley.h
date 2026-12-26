#ifndef STACK_LAYERS_VALLEY_H
#define STACK_LAYERS_VALLEY_H

// (#2516 new stack, board 11826 point 2) Valley sides and foot lines, per tile, continuing the parent's ground. A few
// rounds on a window: water is routed to the steepest lower neighbour and counted a short way down (the parent's rivers are
// left alone); the ground is cut where water gathers (gullies), soft beds are lowered more than hard ones on steep faces
// (benches), what was cut is carried down and dropped where the ground turns gentle (scree fans, ragged foot lines), and
// steep faces fail to what their bed can stand. Nothing is added from noise: noise only says where the rock is weak (joints)
// and how a bed's level and strength change sideways. Jacobi everywhere, so the halo is the number of steps.
#include "rock.h"

namespace stack {

// The rock as the small layers see it: a bed's level wanders sideways (so beds are not contour lines and their thickness
// varies) and its contrast comes and goes (0 to 1.5 times). Hardness 100 to 1150.
struct Bed { int32_t shift = 0, patch = 1024; }; // mm up or down, and the contrast in 1024ths
inline Bed BedAt(int64_t px, int64_t py, uint64_t seed) {
    const int64_t shift = (int64_t)TurnedNoise(px, py, 230, seed + 0xB1, 2) * 9000 / 32768 + (int64_t)TurnedNoise(px, py, 70, seed + 0xB2, 5) * 4000 / 32768; // mm
    const int64_t patch = std::clamp<int64_t>(512 + (int64_t)TurnedNoise(px, py, 140, seed + 0xB3, 4) * 2048 / 32768, 0, 1536);
    return { (int32_t)shift, (int32_t)patch };
}
inline int32_t BedHard(const Column& c, int32_t h, int cell, const Bed& bed) {
    const int64_t hard = RockHard(c, h + bed.shift, std::min(cell, 10));
    return (int32_t)std::clamp<int64_t>(550 + (hard - 550) * bed.patch / 1024, 100, 1150);
}

// Inputs: height, lake, area (of the finest rivers, nearest node), rain, the rock column, and "water" (distance to the river's
// channel, mm) when the river curves are on. Settings: rounds, reach (accumulation steps a round), cut, scree (permille
// slope under which the load is dropped). Outputs: height mm, scree mm (dropped here), gully mm (cut here).
inline void Valley(const Tile& t) {
    const int H = t.halo, W = t.w + 2 * H, D = t.h + 2 * H, cell = t.cell;
    const size_t N = (size_t)W * D;
    const int32_t *h = t.inputs[0], *lake = t.inputs[1], *area = t.inputs[2], *rain = t.inputs[3];
    Columns rock;
    for (int k = 0; k < kColumnFields; ++k) rock.f[k] = t.inputs[4 + k];
    const int32_t* water = t.inputs.size() > 4 + (size_t)kColumnFields ? t.inputs[4 + kColumnFields] : nullptr;
    const int rounds = t.set[0], reach = t.set[1];
    const int64_t power = t.set[2], repose = t.set[3], sheet = t.set[4], sway = t.set[5];
    std::vector<int32_t> z(h, h + N), nz(N), rcv(N, -1), acc(N), acc2(N), way(N), cut(N), q(N), q2(N), dep(N, 0), scree(N, 0), gully(N, 0), slope(N, 0);
    std::vector<uint8_t> free(N), donors(N), joint(N), hard(N);
    std::vector<Bed> bed(N);
    const ptrdiff_t nb[8] = { -W - 1, -W, -W + 1, -1, 1, W - 1, W, W + 1 };
    const int64_t len[8] = { 1448, 1024, 1448, 1024, 1024, 1448, 1024, 1448 };
    for (int y = 0; y < D; ++y)
        for (int x = 0; x < W; ++x) {
            const size_t c = (size_t)y * W + x;
            const int64_t px = (t.i0 - H + x) * cell, py = (t.j0 - H + y) * cell;
            // left alone: sea, lakes, the big rivers and the ground beside a channel
            free[c] = h[c] > 1000 && lake[c] < 200 && area[c] < 400 && (!water || water[c] > std::max(8000, cell * 1500));
            bed[c] = BedAt(px, py, t.seed);
            // joints: narrow lines of weak rock in two directions; water and frost follow them
            const int64_t a = std::abs(TurnedNoise(px, py, 90, t.seed + 0xA0, 1)), b = std::abs(TurnedNoise(px, py, 37, t.seed + 0xA1, 6));
            joint[c] = (uint8_t)std::min<int64_t>(255, std::max<int64_t>(0, 9000 - a) * 200 / 9000 + std::max<int64_t>(0, 7000 - b) * 120 / 7000);
            // What the water feels besides the ground (never added to it): the rock's unevenness and its joints. Without it
            // a smooth parent slope gets ruled rills side by side; with it they wander and join.
            way[c] = (int32_t)(((int64_t)TurnedNoise(px, py, 8 * cell, t.seed + 0xA2, 3) * 450 + (int64_t)TurnedNoise(px, py, 3 * cell, t.seed + 0xA3, 7) * 170
                                + (int64_t)TurnedNoise(px, py, 21 * cell, t.seed + 0xA4, 2) * 700) * cell / 32768 * sway / 100 - (int64_t)joint[c] * cell);
        }
    auto inner = [&](auto&& fn) {
        for (int y = 1; y < D - 1; ++y)
            for (int x = 1; x < W - 1; ++x) fn((size_t)y * W + x, x, y);
    };
    for (int r = 0; r < rounds; ++r) {
        inner([&](size_t c, int x, int y) {
            hard[c] = (uint8_t)(BedHard(rock.at(c), z[c], cell, bed[c]) / 5);
            int64_t best = 0; int to = -1;
            const uint64_t id = ((uint64_t)(t.i0 - H + x) * 0x9e3779b1u) ^ ((uint64_t)(t.j0 - H + y) << 32);
            const uint32_t turn = Hash32(t.seed ^ id ^ 0xF10Full);
            for (int k = 0; k < 8; ++k) {
                const int64_t fall = (int64_t)z[c] + way[c] - z[c + nb[k]] - way[c + nb[k]];
                if (fall <= 0) continue;
                const int64_t s = fall * 1024 / len[k] * (224 + ((turn >> (k * 3)) & 63));
                if (s > best) { best = s; to = k; }
            }
            rcv[c] = to;
            // permille, of the ground itself: the steepest fall to any neighbour
            int64_t steep = 0;
            for (int k = 0; k < 8; ++k) steep = std::max(steep, ((int64_t)z[c] - z[c + nb[k]]) * 1024 / (len[k] * cell));
            slope[c] = (int32_t)steep;
        });
        std::fill(donors.begin(), donors.end(), 0);
        inner([&](size_t c, int, int) { if (rcv[c] >= 0) donors[c + nb[rcv[c]]] |= (uint8_t)(1 << (7 - rcv[c])); });
        // nodes upstream within `reach` steps
        for (size_t c = 0; c < N; ++c) acc[c] = std::clamp(rain[c] * 16 / 1000, 4, 40); // a node's own rain, 16ths
        acc2 = acc;
        for (int s = 0; s < reach; ++s) {
            inner([&](size_t c, int, int) {
                int32_t a = std::clamp(rain[c] * 16 / 1000, 4, 40);
                for (uint32_t m = donors[c]; m; m &= m - 1) a += acc[c + nb[__builtin_ctz(m)]];
                acc2[c] = std::min(a, 64000);
            });
            acc.swap(acc2);
        }
        // the cut, mm
        inner([&](size_t c, int, int) {
            cut[c] = 0;
            if (!free[c] || rcv[c] < 0) return;
            const int64_t soft = 1180 - hard[c] * 5, s = std::min<int64_t>(slope[c], 1200);
            // 16 x (root of the rained-on node count, less where a gully starts: early in shale, late in hard rock)
            const int64_t a = (int64_t)Isqrt((uint64_t)acc[c] * 16) - 44 - (int64_t)hard[c] * 5 * 50 / 1000;
            int64_t d = 0;
            if (a > 0 && s > 50) d = power * cell * a / 16 * std::min<int64_t>(s - 50, 500) / 400 * (soft + joint[c] * 3) / 600; // gullies
            if (s > 220) d += (int64_t)cell * std::max<int64_t>(0, soft - 250) * std::min<int64_t>(s - 220, 500) / 500 * sheet / 60; // soft beds lie back
            d = std::min<int64_t>(d, (int64_t)cell * 600);
            const int64_t fall = (int64_t)z[c] - z[c + nb[rcv[c]]];
            cut[c] = (int32_t)std::min<int64_t>(d, std::max<int64_t>(0, fall) * 3 / 4);
        });
        // a gully has a width: the cut is spread over its sides (else a slanting one is a string of one-node pits and a
        // smooth slope gets hatched). Weights 4, 2, 1 round the node, twice.
        for (int pass = 0; pass < 2; ++pass) {
            nz.assign(cut.begin(), cut.end());
            inner([&](size_t c, int, int) {
                if (!free[c]) return;
                int64_t sum = (int64_t)nz[c] * 4;
                for (int k = 0; k < 8; ++k) sum += (int64_t)nz[c + nb[k]] * (len[k] == 1024 ? 2 : 1);
                cut[c] = (int32_t)(sum / 16);
            });
        }
        // carried down, dropped on gentle ground
        q = cut; q2 = cut;
        auto drops = [&](size_t c) -> int32_t {
            if (!free[c] || slope[c] >= repose) return 0;
            return (int32_t)std::min<int64_t>((int64_t)q[c] * (repose - slope[c]) / repose / 2, (int64_t)cell * 120);
        };
        for (int s = 0; s < reach; ++s) {
            inner([&](size_t c, int, int) {
                int64_t a = cut[c];
                for (uint32_t m = donors[c]; m; m &= m - 1) { const size_t o = c + nb[__builtin_ctz(m)]; a += q[o] - drops(o); }
                q2[c] = (int32_t)std::min<int64_t>(a, 1 << 28);
            });
            q.swap(q2);
        }
        inner([&](size_t c, int, int) {
            const int32_t d = drops(c);
            z[c] += d - cut[c];
            scree[c] += d; gully[c] += cut[c];
        });
        // walls fail to what their bed can stand: 750 (soft) to 2200 permille (hard); scree 700
        for (int pass = 0; pass < 3; ++pass) {
            nz = z;
            auto stand = [&](size_t c) -> int64_t { return scree[c] > cell * 60 ? 700 : 450 + (int64_t)hard[c] * 5 * 16 / 10; };
            inner([&](size_t c, int, int) {
                if (!free[c]) return;
                const int64_t mine = stand(c);
                int64_t d = 0;
                for (int k = 1; k < 8; k += (k == 1 || k == 4) ? 2 : 1) { // the four straight neighbours: 1, 3, 4, 6
                    const size_t o = c + nb[k];
                    if (!free[o]) continue;
                    const int64_t fall = (int64_t)z[c] - z[o], a = mine * cell, b = stand(o) * cell;
                    if (fall > a) d -= (fall - a) / 8;
                    else if (-fall > b) d += (-fall - b) / 8;
                }
                nz[c] = (int32_t)(z[c] + d);
            });
            z.swap(nz);
        }
    }
    // What the rounds changed, evened over the neighbours: the parent's ground stays as sharp as it was, and nothing of
    // one node's size is added (that reads as hatching).
    for (size_t c = 0; c < N; ++c) z[c] -= h[c];
    for (int pass = 0; pass < 2; ++pass) {
        nz = z;
        inner([&](size_t c, int, int) {
            if (!free[c]) return;
            int64_t sum = (int64_t)nz[c] * 4;
            for (int k = 0; k < 8; ++k) sum += (int64_t)nz[c + nb[k]] * (len[k] == 1024 ? 2 : 1);
            z[c] = (int32_t)(sum / 16);
        });
    }
    for (size_t c = 0; c < N; ++c) z[c] += h[c];
    for (int y = 0; y < t.h; ++y)
        for (int x = 0; x < t.w; ++x) {
            const size_t c = (size_t)(y + H) * W + x + H, o = (size_t)y * t.w + x;
            t.out(0)[o] = z[c];
            t.out(1)[o] = scree[c];
            t.out(2)[o] = gully[c];
        }
}

// water: the river curves are in the list, so their channel distance can be read.
inline Layer ValleyLayer(const char* name, int cell, bool water) {
    Layer l; l.name = name; l.cell = cell; l.cpu = Valley; l.smooth = 4;
    l.in = { "height", "lake", "area", "rain" };
    for (const char* n : kColumnName) l.in.push_back(n);
    if (water) l.in.push_back("water");
    l.nearest = { "area" };
    const int reach = 12; // nodes (24 m at 2 m: looking twice as far cost four times the time and showed nothing)
    l.out = { { "height", "mm" }, { "scree", "mm dropped" }, { "gully", "mm cut" } };
    l.settings = { { "rounds", 1 }, { "reach", reach }, { "gcut", 0 }, { "repose", 450 }, { "sheet", 30 }, { "way", 100 } };
    l.version = 2;
    l.halo = 1 * (2 * reach + 8) + 4; // one round (board 11968: its own gullies left loose slots and are off); a round: routing 2, two walks of `reach`, the sides 2, the drop 1, three wall passes
    return l;
}

} // namespace stack

#endif // STACK_LAYERS_VALLEY_H

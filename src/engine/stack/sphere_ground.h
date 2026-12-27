#ifndef STACK_SPHERE_GROUND_H
#define STACK_SPHERE_GROUND_H

// (#2516 planet gate 1) Layer 1 on the sphere, simple: rock400's fields (layers_rock.h) as functions of the 3D place, so no
// face, edge or corner can show in them. Whole-number maths.
#include "rock.h"
#include "sphere.h"

namespace stack {

// Gradient noise in space on a lattice turned by an exact whole-number rotation (from a quaternion; one of 8, picked by the
// seed and the use, so no lattice direction keeps to one place of the planet). Same spread as TurnedNoise. p in mm, period in m.
inline int32_t Noise3(const Place3& p, int64_t period, uint64_t seed) {
    static const int32_t Q[8][4] = { { 4, 1, 2, 3 }, { 5, 3, 1, 2 }, { 2, 5, 3, 1 }, { 3, 1, 5, 2 }, { 1, 2, 4, 5 }, { 5, 1, 4, 3 }, { 4, 5, 1, 3 }, { 2, 3, 1, 6 } };
    // the 12 edge middles and 8 corners of a cube, length 4096
    static const int32_t E = 2896, C = 2365;
    static const int32_t G[20][3] = { { E, E, 0 }, { -E, E, 0 }, { E, -E, 0 }, { -E, -E, 0 }, { E, 0, E }, { -E, 0, E }, { E, 0, -E }, { -E, 0, -E }, { 0, E, E }, { 0, -E, E }, { 0, E, -E }, { 0, -E, -E },
                                      { C, C, C }, { -C, C, C }, { C, -C, C }, { -C, -C, C }, { C, C, -C }, { -C, C, -C }, { C, -C, -C }, { -C, -C, -C } };
    const int32_t* q = Q[Hash32(seed ^ 0x3c6ef372ull) >> 29];
    const int64_t a = q[0], b = q[1], c = q[2], d = q[3], norm = a * a + b * b + c * c + d * d, P = period * 1000;
    const int64_t r[3] = { (a * a + b * b - c * c - d * d) * p[0] + 2 * (b * c - a * d) * p[1] + 2 * (b * d + a * c) * p[2],
                           2 * (b * c + a * d) * p[0] + (a * a - b * b + c * c - d * d) * p[1] + 2 * (c * d - a * b) * p[2],
                           2 * (b * d - a * c) * p[0] + 2 * (c * d + a * b) * p[1] + (a * a - b * b - c * c + d * d) * p[2] };
    int64_t at[3], u[3], f[3];
    for (int k = 0; k < 3; ++k) {
        const int64_t x = FloorDiv(r[k], norm) + (int64_t)((((uint64_t)Hash32(seed ^ (0xa54ff53aull + k))) * (uint64_t)P) >> 32);
        at[k] = FloorDiv(x, P); u[k] = (x - at[k] * P) * 65536 / P;
        const int64_t s = u[k], e = ((s * (6 * s - 15 * 65536)) >> 16) + 10 * 65536;
        f[k] = (((((s * s) >> 16) * s) >> 16) * e) >> 16;
    }
    int64_t v[8];
    for (int k = 0; k < 8; ++k) {
        const int64_t i = k & 1, j = k >> 1 & 1, l = k >> 2;
        const uint64_t id = ((uint64_t)(at[0] + i) * 0x9e3779b185ebca87ull) ^ ((uint64_t)(at[1] + j) * 0xc2b2ae3d27d4eb4full) ^ ((uint64_t)(at[2] + l) * 0x165667b19e3779f9ull);
        const int32_t* g = G[((uint64_t)Hash32(seed ^ id) * 20) >> 32];
        v[k] = (g[0] * (u[0] - i * 65536) + g[1] * (u[1] - j * 65536) + g[2] * (u[2] - l * 65536)) >> 12;
    }
    auto mix = [](int64_t lo, int64_t hi, int64_t t) { return (lo * (65536 - t) + hi * t) >> 16; };
    const int64_t z = mix(mix(mix(v[0], v[1], f[0]), mix(v[2], v[3], f[0]), f[1]), mix(mix(v[4], v[5], f[0]), mix(v[6], v[7], f[0]), f[1]), f[2]);
    return (int32_t)(z * 9 / 16); // one unit is 65536; 9/8 of a half: the spread of the 2D noise (0.191 against 0.215)
}

// What layer 1 says at a place: rock400's rules. Sizes that would not fit a small planet are cut down with its radius.
struct Start { int32_t height, uplift, rain, rock[kColumnFields]; };
inline Start StartAt(const Place3& p, int64_t radius, uint64_t seed) {
    auto noise = [&](const Place3& q, int64_t period, int use) { return (int64_t)Noise3(q, period, seed + (uint64_t)use); };
    Start o;
    const int64_t cont = noise(p, std::min<int64_t>(48000, radius * 6 / 5), 0), mid = noise(p, std::min<int64_t>(12000, radius / 2), 1), fine = noise(p, 2400, 2);
    o.height = (int32_t)((cont * 500000 + mid * 200000 + fine * 40000) / 32768) + 180000;
    o.rain = (int32_t)(1000 + noise(p, std::min<int64_t>(60000, radius * 2), 4) * 700 / 32768);
    const int64_t mix = std::clamp<int64_t>(16384 + noise(p, 35000, 40), 0, 32768);
    const int64_t foldA = noise({ FloorDiv(p[0], 3), p[1], p[2] }, 3500, 41), foldB = noise({ p[0], FloorDiv(p[1], 3), p[2] }, 3500, 42);
    const int64_t folds = (foldA * mix + foldB * (32768 - mix)) / 32768;
    o.rock[0] = (int32_t)(noise(p, 40000, 43) * 900000 / 32768 + folds * 200000 / 32768 + noise(p, 2500, 44) * 30000 / 32768);
    auto ragged = [&](int use) { return (noise(p, 3500, use) / 5 + noise(p, 1600, use + 1) / 9 + noise(p, 900, use + 2) / 16) * 220 / 100; };
    const int64_t granite = noise(p, 14000, 46) + ragged(51);
    o.rock[1] = (int32_t)granite;
    o.rock[2] = (int32_t)(noise(p, 11000, 47) + ragged(54));
    o.rock[3] = (int32_t)(noise(p, 10000, 49) + noise(p, 3000, 45) / 6);
    o.rock[4] = (int32_t)std::clamp<int64_t>(32768 + noise(p, 20000, 50) * 2, 0, 65535);
    o.rock[5] = 4000; o.rock[6] = 0;
    const int64_t belt = std::max<int64_t>(0, 32768 - 2 * std::abs(noise(p, std::min<int64_t>(30000, radius), 3)));
    const int64_t q = std::clamp<int64_t>((granite - MARBLE_AT) * 32768 / (GRANITE_AT - MARBLE_AT), 0, 32768);
    o.uplift = (int32_t)(belt * 40000 / 32768 + q * q / 32768 * (3 * 32768 - 2 * q) / 32768 * 9000 / 32768);
    return o;
}

} // namespace stack

#endif // STACK_SPHERE_GROUND_H

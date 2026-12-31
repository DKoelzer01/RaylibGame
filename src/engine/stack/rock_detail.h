#ifndef STACK_ROCK_DETAIL_H
#define STACK_ROCK_DETAIL_H

// Diag only, integer-only detail noise for rock: per-step course tables and massive-block values.
#include "rock.h"
#include <vector>

namespace stack {

struct DetailTable { int16_t raw[65][2560]; int16_t val[65][2560]; };
inline const DetailTable& DetailRows();

// Take off the running mean over 64 quarters (16 m), window centred on q
// (q - 32 .. q + 31, wrapping over the 640 m round). One pass only: courses of
// metres always leave a rest over 16 m, and more passes do not help (16024).
inline void RemoveRunningMean(int16_t* v) {
    int16_t next[2560];
    for (int q = 0; q < 2560; ++q) {
        int sum = 0;
        for (int j = -32; j < 32; ++j) sum += v[(q + j + 2560) % 2560];
        next[q] = (int16_t)std::clamp((int)v[q] - sum / 64, -1000, 1000);
    }
    for (int q = 0; q < 2560; ++q) v[q] = next[q];
}

// Courses per member for (cyc, slot k), the same for all steps: mean real
// member thickness (top - prev, out of 320 quarters) over the 64 steps,
// divided by the mean course (2 quarters shale, 7 otherwise), rounded, >= 1.
inline int DetailCourseCount(int cyc, int k) {
    static const uint8_t slot[5] = { kShale, kShale, kSandstone, kShale, kLimestone };
    int meanQ = 0;
    for (int s = 0; s < Sequences::STEPS; ++s) {
        int a, w; Sequences::SeqMix(s, a, w);
        int thq[5], total = 0;
        for (int j = 0; j < 5; ++j) { thq[j] = MemberTh(a, w, cyc, j, 4); total += thq[j]; }
        int run = 0, prev = 0;
        for (int j = 0; j <= k; ++j) {
            run += thq[j];
            const int top = j == 4 ? 320 : (int)((int64_t)run * 320 / std::max(1, total));
            if (j == k) meanQ += top - prev;
            prev = top;
        }
    }
    meanQ /= Sequences::STEPS;
    const int meanCourseQ = slot[k] == kShale ? 2 : 7;
    return std::max(1, (meanQ + meanCourseQ / 2) / meanCourseQ);
}

inline const DetailTable& DetailRows() {
    static const DetailTable table = [] {
        DetailTable t{};
        static const uint8_t slot[5] = { kShale, kShale, kSandstone, kShale, kLimestone };
        // n(cyc,k) is the same for all steps: the member's real thickness
        // (top - prev, out of 320 quarters) averaged over the 64 steps, divided
        // by the rock's mean course (2 quarters shale, 7 otherwise), rounded,
        // at least 1. MemberTh alone is only a share until divided by total.
        int n[8][5];
        for (int cyc = 0; cyc < 8; ++cyc) for (int k = 0; k < 5; ++k) {
            int meanQ = 0;
            for (int s = 0; s < Sequences::STEPS; ++s) {
                int a, w; Sequences::SeqMix(s, a, w);
                int thq[5], total = 0;
                for (int j = 0; j < 5; ++j) { thq[j] = MemberTh(a, w, cyc, j, 4); total += thq[j]; }
                int run = 0, prev = 0;
                for (int j = 0; j <= k; ++j) {
                    run += thq[j];
                    const int top = j == 4 ? 320 : (int)((int64_t)run * 320 / std::max(1, total));
                    if (j == k) meanQ += top - prev;
                    prev = top;
                }
            }
            meanQ /= Sequences::STEPS;
            const int meanCourseQ = slot[k] == kShale ? 2 : 7;
            n[cyc][k] = std::max(1, (meanQ + meanCourseQ / 2) / meanCourseQ);
        }
        for (int s = 0; s < 64; ++s) {
            int a, w; Sequences::SeqMix(s, a, w);
            for (int cyc = 0; cyc < 8; ++cyc) {
                int thq[5], total = 0;
                for (int k = 0; k < 5; ++k) { thq[k] = MemberTh(a, w, cyc, k, 4); total += thq[k]; }
                int prev = 0;
                for (int k = 0; k < 5; ++k) {
                    int run = 0; for (int j = 0; j <= k; ++j) run += thq[j];
                    const int top = k == 4 ? 320 : (int)((int64_t)run * 320 / std::max(1, total));
                    const int memberQ = top - prev;
                    if (memberQ >= 1) {
                        const int cnt = n[cyc][k];
                        std::vector<int> rel(cnt);
                        int sumRel = 0;
                        for (int j = 0; j < cnt; ++j) { rel[j] = 512 + (int)(Hash32(0xD00Eull + ((uint64_t)cyc << 24) + ((uint64_t)k << 16) + (uint64_t)j) % 1025); sumRel += rel[j]; }
                        int cum = 0;
                        for (int j = 0; j < cnt; ++j) {
                            const int begin = (int)((int64_t)cum * memberQ / sumRel);
                            cum += rel[j];
                            const int end = (int)((int64_t)cum * memberQ / sumRel);
                            int value = (int)(Hash32(0xD00Dull + ((uint64_t)cyc << 24) + ((uint64_t)k << 16) + (uint64_t)j) % 1001) - 500;
                            if (slot[k] == kShale) value -= 300;
                            // Lowest quarter of each course is the parting: 500 lower.
                            // A course under one quarter (begin == end) falls away.
                            for (int q = begin; q < end; ++q) t.raw[s][cyc * 320 + prev + q] = (int16_t)(value - (q == begin ? 500 : 0));
                        }
                    }
                    prev = top;
                }
            }
            for (int q = 0; q < 2560; ++q) t.val[s][q] = t.raw[s][q];
            RemoveRunningMean(t.val[s]);
        }
        { int q = 0, course = 0;
          while (q < 2560) { // karst: courses 1..4 m (4..16 quarters), own salt
              const int th = 4 + (int)(Hash32(0x5A17ull + (uint64_t)course) % 13);
              const int value = (int)(Hash32(0x5A18ull + (uint64_t)course) % 1001) - 500;
              for (int j = 0; j < th && q < 2560; ++j, ++q) t.raw[64][q] = (int16_t)(value - (j == 0 ? 500 : 0)); // lowest quarter: parting
              ++course; }
          for (int qq = 0; qq < 2560; ++qq) t.val[64][qq] = t.raw[64][qq];
          RemoveRunningMean(t.val[64]); }
        return t;
    }();
    return table;
}

inline int DetailD(int step, int64_t z_mm) {
    const int64_t q = FloorDiv(z_mm, 250), f = z_mm - q * 250;
    const int r = (int)(q - FloorDiv(q, 2560) * 2560);
    const int row = std::clamp(step, 0, 64);
    const int v0 = DetailRows().val[row][r], v1 = DetailRows().val[row][(r + 1) % 2560];
    return v0 + (int)((int64_t)(v1 - v0) * f / 250);
}

inline int BrokenMix(const Column& c) {
    const int d = std::abs(c.fault);
    return c.faultw <= 0 || d >= 225 ? 0 : std::min(c.faultw, 1000) * std::min(150, 225 - d) / 150;
}

// --- v2 rule (16037, cured 16049): hashed joints, bent coordinates, smooth
// noise. 32-bit only: terrain_density.comp is #version 430 and 64-bit integer
// arithmetic needs GL_ARB_gpu_shader_int64, which is not core and not
// guaranteed on the minimum GPU. GLSL form of H32: u = uint(v), the low 32
// bits (no fold: folding mirrored -k-1 onto k); m ^= u * 0x9E3779B9u;
// m *= 0x85EBCA6Bu; m ^= m >> 13; m *= 0xC2B2AE35u; m ^= m >> 16. Same order,
// same constants, both sides.
inline uint32_t H32(int64_t a, int64_t b, int64_t c, uint32_t s) {
    uint32_t m = s;
    for (int64_t v : {a, b, c}) {
        const uint32_t u = (uint32_t)v;
        m ^= u * 0x9E3779B9u; m *= 0x85EBCA6Bu; m ^= m >> 13; m *= 0xC2B2AE35u; m ^= m >> 16;
    }
    return m;
}

// Smooth value noise, -1000..1000, whole numbers; period P mm.
inline int Noise2(int64_t x, int64_t y, int64_t z, int64_t P, uint32_t s) {
    const int64_t i = FloorDiv(x, P), j = FloorDiv(y, P), k = FloorDiv(z, P);
    auto f = [&](int64_t a) { const int64_t t = a * 1024 / P; return t * t * (3072 - 2 * t) / (1024 * 1024); };
    const int64_t a = f(x - i * P), b = f(y - j * P), c = f(z - k * P);
    int64_t r[8];
    for (int q = 0; q < 8; ++q) r[q] = (int64_t)(H32(i + (q & 1), j + (q >> 1 & 1), k + (q >> 2), s) % 2001) - 1000;
    for (int q = 0; q < 4; ++q) r[q] = r[2 * q] + (r[2 * q + 1] - r[2 * q]) * a / 1024;
    r[0] += (r[1] - r[0]) * b / 1024; r[2] += (r[3] - r[2]) * b / 1024;
    return (int)(r[0] + (r[2] - r[0]) * c / 1024);
}

// The bend noises (salts 11, 12, 13), the bulge (25) and Beds2's depth (43)
// are worked out only at the points of a GLOBAL lattice and go linearly
// between (three integer lerps in turn, each /1000, fits int32; the weighted
// sum wx*wy*wz reaches 1e12). The lattice sits at whole metres of the world
// (2 m for the quiet size, whose noises have periods of 9 and 12 m; 1 m for
// the small size), so the value stays a function of the position. The plain
// rule and the block evaluator share this form and these spacings, so they
// agree to the bit.
inline int32_t Lerp1000(int32_t a, int32_t b, int64_t f) { return (int32_t)(a + (int64_t)(b - a) * f / 1000); }
inline int LatPlain(int64_t x, int64_t y, int64_t z, int64_t P, uint32_t s, int64_t step) {
    const int64_t i = FloorDiv(x, step), j = FloorDiv(y, step), k = FloorDiv(z, step);
    const int64_t fx = x - i * step, fy = y - j * step, fz = z - k * step;
    int32_t v[8];
    for (int q = 0; q < 8; ++q)
        v[q] = (int32_t)Noise2(i * step + (q & 1) * step, j * step + (q >> 1 & 1) * step, k * step + (q >> 2) * step, P, s);
    int32_t t[4];
    for (int q = 0; q < 4; ++q) t[q] = Lerp1000(v[2 * q], v[2 * q + 1], fx);
    const int32_t u = Lerp1000(t[0], t[1], fy), w = Lerp1000(t[2], t[3], fy);
    return Lerp1000(u, w, fz);
}

// int32-safe form of u = FloorDiv(X*891 - Y*454, 1000), v = FloorDiv(Y*891 +
// X*454, 1000): X*891 overflows 32 bits from about 2400 m. Exact: split off
// the whole metres, the remainder term is bounded by 1000*891.
inline void UV32(int64_t X, int64_t Y, int64_t& u, int64_t& v) {
    const int64_t qx = FloorDiv(X, 1000), rx = X - qx * 1000;
    const int64_t qy = FloorDiv(Y, 1000), ry = Y - qy * 1000;
    u = qx * 891 - qy * 454 + FloorDiv(rx * 891 - ry * 454, 1000);
    v = qy * 891 + qx * 454 + FloorDiv(ry * 891 + rx * 454, 1000);
}

// Cell of `a` on joints at k*w + jitter (+-0.35 w); lo/hi: distance to its
// two joints.
inline int64_t Cell2(int64_t a, int64_t w, int64_t p, int64_t q, uint32_t s, int64_t& lo, int64_t& hi) {
    auto J = [&](int64_t k) { return k * w + ((int64_t)(H32(k, p, q, s) % 701) - 350) * w / 1000; };
    int64_t k = FloorDiv(a, w);
    if (a < J(k)) --k; else if (a >= J(k + 1)) ++k;
    lo = a - J(k); hi = J(k + 1) - a;
    return k;
}

inline int Block2(int64_t x, int64_t y, int64_t z, int type, int64_t w, int64_t h) {
    const int64_t step = 1000; // 16158: 2 m lattice creased (v4); all noises 1 m as in v3
    const int64_t X = x + LatPlain(x, y, z, w * 2, 11, step) * w * 35 / 100 / 1000;
    const int64_t Y = y + LatPlain(x, y, z, w * 2, 12, step) * w * 35 / 100 / 1000;
    const int64_t Z = z + LatPlain(x, y, FloorDiv(z, 2), w * 2, 13, step) * h * 35 / 100 / 1000;
    int64_t u, v; UV32(X, Y, u, v);
    int64_t l[6];
    const int64_t row = Cell2(Z, h, 0, 0, 21 + (uint32_t)type, l[0], l[1]);
    const int64_t gu = FloorDiv(row + (int64_t)(H32(FloorDiv(u, w * 3), 0, 0, 34) % 3), 3);
    const int64_t gv = FloorDiv(row + (int64_t)(H32(FloorDiv(v, w * 3), 0, 0, 35) % 3), 3);
    const int64_t bx = Cell2(u, w, gu, 0, 22, l[2], l[3]);
    const int64_t by = Cell2(v, w, gv, 0, 23, l[4], l[5]);
    int val = (int)(H32(bx, by, row, 24 + (uint32_t)type) % 241) - 120
        + LatPlain(x, y, z, w * 3 / 2, 25, 1000) * 28 / 100;
    int dip = 0;
    const uint32_t s[6] = { H32(row, bx >> 1, by >> 1, 31), H32(row + 1, bx >> 1, by >> 1, 31),
        H32(bx, by >> 1, gu, 32), H32(bx + 1, by >> 1, gu, 32),
        H32(by, bx >> 1, gv, 33), H32(by + 1, bx >> 1, gv, 33) };
    for (int q = 0; q < 6; ++q) {
        int deep = (int)(s[q] % 1000); deep = deep < 450 ? 0 : (deep - 350) * 11 / 10;
        const int64_t r = 300 + w / 20;
        if (l[q] < r) dip = std::max(dip, (int)(deep * (r - l[q]) / r));
    }
    return std::clamp(val - dip, -1000, 1000);
}

// Both fixed sizes (6 x 4.5 m quiet, 2 x 1.5 m broken) are worked out and
// their VALUES mixed by `broken`; at the ends only one size is worked out.
// The sizes never depend on `broken` (see 16016).
inline int Massive2(int64_t x, int64_t y, int64_t z, int type, int br) {
    if (br <= 0) return Block2(x, y, z, type, 6000, 4500);
    if (br >= 1000) return Block2(x, y, z, type, 2000, 1500);
    return std::clamp((int)(((int64_t)Block2(x, y, z, type, 6000, 4500) * (1000 - br)
        + (int64_t)Block2(x, y, z, type, 2000, 1500) * br) / 1000), -1000, 1000);
}

// Beds2 z-shift depends on (x, y) only: once per column.
inline int64_t Beds2Shift(int64_t x, int64_t y) {
    return Noise2(x, y, 0, 23000, 41) * 350 / 1000 + Noise2(x, y, 0, 7000, 42) * 120 / 1000;
}
inline int Beds2(int step, int64_t x, int64_t y, int64_t z) {
    const int d = DetailD(step, z + Beds2Shift(x, y));
    const int64_t k = 700 + LatPlain(x, y, z * 3, 6000, 43, 1000) * 6 / 10;
    return (int)std::clamp<int64_t>(d * k / 1000, -1000, 1000);
}

// The one function the picture programs and later game code use, so they
// cannot differ: sediment by step, massive by the v2 blocks.
inline int DetailAt(const Column& c, int64_t x, int64_t y, int32_t z) {
    const int m = Massive(c, z);
    if (m < 0) return Beds2(Sequences::Step(c.seq), x, y, (int64_t)z - c.bed);
    return Massive2(x, y, z, m, BrokenMix(c));
}

// --- Block evaluator (16056 a, 16093): the lattice points of the block's
// box in dense arrays, one per noise, filled once by begin(); the current
// rock block keeps its joint positions, its six depths and its value, and
// u/v ranges are cut at the 3w groups, so a hit needs no hash at all. Same
// bits as the plain rule above (the plain rule takes the same lerps and
// spacings). Fill only the box of the samples with |height - z| < 2 m: the
// fade is 0 beyond. Samples outside the filled box fall back to the plain
// rule for that noise, so the evaluator is correct for any point.
struct Detail2Block {
    struct Dense {
        int64_t step = 1000, ox = 0, oy = 0, oz = 0;
        int nx = 0, ny = 0, nz = 0;
        std::vector<int16_t> v;
        bool ok = false;
        void fill(int64_t xa, int64_t xb, int64_t ya, int64_t yb, int64_t za, int64_t zb, int64_t P, uint32_t s, int64_t step_) {
            step = step_;
            ox = FloorDiv(xa, step) - 1; oy = FloorDiv(ya, step) - 1; oz = FloorDiv(za, step) - 1;
            nx = (int)(FloorDiv(xb, step) - ox + 2);
            ny = (int)(FloorDiv(yb, step) - oy + 2);
            nz = (int)(FloorDiv(zb, step) - oz + 2);
            v.resize((size_t)nx * ny * nz);
            size_t o = 0;
            for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i)
                v[o++] = (int16_t)Noise2((ox + i) * step, (oy + j) * step, (oz + k) * step, P, s);
            ok = true;
        }
        int eval(int64_t x, int64_t y, int64_t z, int64_t P, uint32_t s) const {
            if (ok) {
                const int64_t i = FloorDiv(x, step), j = FloorDiv(y, step), k = FloorDiv(z, step);
                const int ix = (int)(i - ox), iy = (int)(j - oy), iz = (int)(k - oz);
                if (ix >= 0 && ix < nx && iy >= 0 && iy < ny && iz >= 0 && iz < nz) {
                    const int64_t fx = x - i * step, fy = y - j * step, fz = z - k * step;
                    const int16_t* pp = &v[((size_t)iz * ny + iy) * nx + ix];
                    const int16_t* qq = pp + (size_t)nx * ny;
                    return Lerp1000(Lerp1000(Lerp1000(pp[0], pp[1], fx), Lerp1000(pp[nx], pp[nx + 1], fx), fy),
                        Lerp1000(Lerp1000(qq[0], qq[1], fx), Lerp1000(qq[nx], qq[nx + 1], fx), fy), fz);
                }
            }
            return LatPlain(x, y, z, P, s, step);
        }
        // Cell indices already worked out by the caller: no FloorDiv here.
        // Falls back to the plain rule for that noise when outside the box.
        int at(int64_t i, int64_t j, int64_t k, int64_t fx, int64_t fy, int64_t fz, int64_t x, int64_t y, int64_t z, int64_t P, uint32_t s) const {
            if (ok) {
                const int ix = (int)(i - ox), iy = (int)(j - oy), iz = (int)(k - oz);
                if (ix >= 0 && ix < nx && iy >= 0 && iy < ny && iz >= 0 && iz < nz) {
                    const int16_t* pp = &v[((size_t)iz * ny + iy) * nx + ix];
                    const int16_t* qq = pp + (size_t)nx * ny;
                    return Lerp1000(Lerp1000(Lerp1000(pp[0], pp[1], fx), Lerp1000(pp[nx], pp[nx + 1], fx), fy),
                        Lerp1000(Lerp1000(qq[0], qq[1], fx), Lerp1000(qq[nx], qq[nx + 1], fx), fy), fz);
                }
            }
            return LatPlain(x, y, z, P, s, step);
        }
    };
    struct Size {
        int64_t w = 0, h = 0, step = 1000, dstep = 1000; // d (salt 25) stays 1 m; bends use step
        Dense a, b, c, d; // salts 11, 12, 13, 25
        int64_t z0 = 1, z1 = 0, u0 = 1, u1 = 0, v0 = 1, v1 = 0;
        int64_t ju0 = 0, ju1 = 0, jv0 = 0, jv1 = 0;
        int val = 0;
        int deep[6] = {};
    };
    Size s[2]; // 0 = quiet (6 x 4.5 m), 1 = broken (2 x 1.5 m)
    Dense beds43;
    int type = 0;
    struct Shift { int64_t x = 0, y = 0, val = 0; bool ok = false; };
    Shift shifts[1024];

    void begin(int64_t xa, int64_t xb, int64_t ya, int64_t yb, int64_t za, int64_t zb, int t, bool big, bool small) {
        type = t;
        for (int i = 0; i < 2; ++i) {
            if (!(i ? small : big)) continue;
            Size& S = s[i];
            S.w = i ? 2000 : 6000; S.h = i ? 1500 : 4500; S.step = 1000; // 16158: bends 1 m too
            S.a.fill(xa, xb, ya, yb, za, zb, S.w * 2, 11, S.step);
            S.b.fill(xa, xb, ya, yb, za, zb, S.w * 2, 12, S.step);
            S.c.fill(xa, xb, ya, yb, FloorDiv(za, 2), FloorDiv(zb, 2), S.w * 2, 13, S.step);
            S.d.fill(xa, xb, ya, yb, za, zb, S.w * 3 / 2, 25, S.dstep);
            S.z0 = 1; S.z1 = 0; S.u0 = 1; S.u1 = 0; S.v0 = 1; S.v1 = 0;
        }
        beds43.fill(xa, xb, ya, yb, za * 3, zb * 3, 6000, 43, 1000);
    }
    __attribute__((noinline)) void miss(Size& S, int64_t Z, int64_t u, int64_t v) {
        const int64_t w = S.w, h = S.h;
        int64_t lo, hi;
        const int64_t row = Cell2(Z, h, 0, 0, 21 + (uint32_t)type, lo, hi);
        S.z0 = Z - lo; S.z1 = Z + hi;
        const int64_t ku = FloorDiv(u, w * 3), kv = FloorDiv(v, w * 3);
        const int64_t gu = FloorDiv(row + (int64_t)(H32(ku, 0, 0, 34) % 3), 3);
        const int64_t gv = FloorDiv(row + (int64_t)(H32(kv, 0, 0, 35) % 3), 3);
        const int64_t bx = Cell2(u, w, gu, 0, 22, lo, hi);
        S.ju0 = u - lo; S.ju1 = u + hi;
        const int64_t by = Cell2(v, w, gv, 0, 23, lo, hi);
        S.jv0 = v - lo; S.jv1 = v + hi;
        S.u0 = std::max<int64_t>(S.ju0, ku * w * 3); S.u1 = std::min<int64_t>(S.ju1, (ku + 1) * w * 3);
        S.v0 = std::max<int64_t>(S.jv0, kv * w * 3); S.v1 = std::min<int64_t>(S.jv1, (kv + 1) * w * 3);
        const uint32_t sd[6] = { H32(row, bx >> 1, by >> 1, 31), H32(row + 1, bx >> 1, by >> 1, 31),
            H32(bx, by >> 1, gu, 32), H32(bx + 1, by >> 1, gu, 32),
            H32(by, bx >> 1, gv, 33), H32(by + 1, bx >> 1, gv, 33) };
        for (int q = 0; q < 6; ++q) { int d = (int)(sd[q] % 1000); S.deep[q] = d < 450 ? 0 : (d - 350) * 11 / 10; }
        S.val = (int)(H32(bx, by, row, 24 + (uint32_t)type) % 241) - 120;
    }
    int block(Size& S, int64_t x, int64_t y, int64_t z) {
        const int64_t w = S.w, h = S.h, step = S.step;
        const int64_t i = FloorDiv(x, step), j = FloorDiv(y, step), k = FloorDiv(z, step);
        const int64_t fx = x - i * step, fy = y - j * step, fz = z - k * step;
        const int64_t zz = FloorDiv(z, 2);
        const int64_t k2 = FloorDiv(zz, step), fz2 = zz - k2 * step;
        const int64_t id = FloorDiv(x, S.dstep), jd = FloorDiv(y, S.dstep), kd = FloorDiv(z, S.dstep);
        const int64_t fxd = x - id * S.dstep, fyd = y - jd * S.dstep, fzd = z - kd * S.dstep;
        const int64_t X = x + S.a.at(i, j, k, fx, fy, fz, x, y, z, w * 2, 11) * w * 35 / 100 / 1000;
        const int64_t Y = y + S.b.at(i, j, k, fx, fy, fz, x, y, z, w * 2, 12) * w * 35 / 100 / 1000;
        const int64_t Z = z + S.c.at(i, j, k2, fx, fy, fz2, x, y, zz, w * 2, 13) * h * 35 / 100 / 1000;
        int64_t u, v; UV32(X, Y, u, v);
        if (!(Z >= S.z0 && Z < S.z1 && u >= S.u0 && u < S.u1 && v >= S.v0 && v < S.v1)) miss(S, Z, u, v);
        const int64_t l[6] = { Z - S.z0, S.z1 - Z, u - S.ju0, S.ju1 - u, v - S.jv0, S.jv1 - v };
        int dip = 0;
        const int64_t r = 300 + w / 20;
        for (int q = 0; q < 6; ++q) if (l[q] < r && S.deep[q]) dip = std::max(dip, (int)(S.deep[q] * (r - l[q]) / r));
        return std::clamp(S.val + S.d.at(id, jd, kd, fxd, fyd, fzd, x, y, z, w * 3 / 2, 25) * 28 / 100 - dip, -1000, 1000);
    }
    int massive(int64_t x, int64_t y, int64_t z, int br) {
        if (br <= 0) return block(s[0], x, y, z);
        if (br >= 1000) return block(s[1], x, y, z);
        return std::clamp((int)(((int64_t)block(s[0], x, y, z) * (1000 - br)
            + (int64_t)block(s[1], x, y, z) * br) / 1000), -1000, 1000);
    }
    int64_t shift(int64_t x, int64_t y) {
        const uint32_t hx = (uint32_t)(x * 2654435761u) ^ (uint32_t)((x * 2654435761u) >> 32);
        const uint32_t hy = (uint32_t)(y * 2246822519u) ^ (uint32_t)((y * 2246822519u) >> 32);
        uint32_t idx = (hx ^ hy) & 1023;
        for (int probe = 0; probe < 8; ++probe) {
            Shift& e = shifts[idx];
            if (!e.ok || (e.x == x && e.y == y)) {
                if (!e.ok) e = { x, y, Beds2Shift(x, y), true };
                return e.val;
            }
            idx = (idx + 1) & 1023;
        }
        Shift& e = shifts[idx]; // evict the probe-end slot
        e = { x, y, Beds2Shift(x, y), true };
        return e.val;
    }
    int beds(int step, int64_t x, int64_t y, int64_t z, int64_t sh) {
        const int d = DetailD(step, z + sh);
        const int64_t k = 700 + beds43.eval(x, y, z * 3, 6000, 43) * 6 / 10;
        return (int)std::clamp<int64_t>(d * k / 1000, -1000, 1000);
    }
};



// Depth fade (16049): full down to 1 m from the surface, zero from 2 m,
// the same above it. d = distance from the surface in mm.
inline int FadePermille(int64_t d) { const int64_t a = std::abs(d); return a <= 1000 ? 1000 : a >= 2000 ? 0 : 1000 - (int)((a - 1000) * 1000 / 1000); }

inline int32_t DetailOffset(int64_t amp, int64_t d, int64_t weight, int64_t fade) {
    return (int32_t)((int64_t)amp * d * weight * fade / 1000000000LL);
}

} // namespace stack

#endif

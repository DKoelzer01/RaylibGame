// (#4904) Exact fast paths for the S0 kernels' __int128 divisions (swe.cpp, swe3d.cpp).
//
// The S0 products are formed in __int128 so they cannot overflow, and a plain `n / d` on __int128 is a libgcc call
// (__divti3) even when both operands are small or d is a constant. These helpers return the very same value:
//
// DivI128(n, d) == n / d for every d != 0 (C++ __int128 division, truncated toward zero). When n and d both fit in
//   int64 and d != -1 it divides in int64: C++ integer division truncates toward zero at every width, and |n / d| <= |n|
//   so the int64 quotient is the exact quotient (d == -1 is excluded only for INT64_MIN / -1 = 2^63, which does not fit;
//   the __int128 path handles it). Otherwise it runs the original __int128 division. No range assumption is needed for
//   exactness; the operand ranges only decide how often the fast path is taken. With a constant d (1e6, 1e9, 2, 16, 64)
//   the int64 division compiles to a multiply-high and shifts, with no call and no divide instruction.
//
// RecipU63(d): floor(x / d) for 0 <= x < 2^63 and a fixed d >= 1, by one 64 x 64 -> 128 multiply and a shift. With
//   l = ceil(log2 d), s = 63 + l and m = ceil(2^s / d), write m d = 2^s + e (0 <= e < d). Then x m / 2^s = x / d + err,
//   err = x e / (d 2^s) < 2^63 d / (d 2^(63 + l)) = 2^-l <= 1 / d. With x = q d + r (0 <= r <= d - 1):
//   q <= x m / 2^s < q + (d - 1) / d + 1 / d = q + 1, so floor(x m / 2^s) = q exactly. m < 2^64: 2^s / d < 2^64 because
//   d > 2^(l - 1), and when d is a power of two 2^s / d = 2^63 is an integer (Granlund & Montgomery 1994, thm 4.2).
//
// RoundDivBy(n, r) == RoundDiv(n, d) of swe3d.cpp (n / d rounded half away from zero, d > 0) for every n: the
//   reciprocal when |n| + d / 2 < 2^63, else the original __int128 expression.
#pragma once

#include <cstdint>

namespace swe {

inline __int128 DivI128(__int128 n, __int128 d) {
    const int64_t a = (int64_t)n, b = (int64_t)d;
    if (__builtin_expect(a == n && b == d && b != -1, 1)) return a / b;
    return n / d;
}

struct RecipU63 {
    uint64_t d = 1, m = (uint64_t)1 << 63;
    unsigned s = 63;
    RecipU63() = default;
    explicit RecipU63(uint64_t div) : d(div) {
        unsigned l = 0;
        while (l < 64 && ((unsigned __int128)1 << l) < div) ++l;          // l = ceil(log2 d)
        s = 63 + l;
        m = (uint64_t)((((unsigned __int128)1 << s) + div - 1) / div);   // ceil(2^s / d) < 2^64 (see above)
    }
    // floor(x / d), x < 2^63
    uint64_t div(uint64_t x) const { return (uint64_t)(((unsigned __int128)x * m) >> s); }
};

inline int64_t RoundDivBy(__int128 n, const RecipU63& r) {
    const __int128 d = (__int128)r.d, lim = ((__int128)1 << 63) - d / 2;   // |n| < lim: |n| + d / 2 < 2^63
    if (__builtin_expect(n >= 0 && n < lim, 1)) return (int64_t)r.div((uint64_t)(n + d / 2));
    if (n < 0 && -n < lim) return -(int64_t)r.div((uint64_t)(-n + d / 2));
    return n >= 0 ? (int64_t)((n + d / 2) / d) : -(int64_t)((-n + d / 2) / d);
}

// RecipU64(d): floor(x / d) for every unsigned 128-bit x and a fixed d >= 1, with no divide instruction: Moller &
//   Granlund, "Improved division by invariant integers" (IEEE TC 2011), algorithm 4 (div_2by1, proven there, thm 2).
//   d is normalised to dn = d << sh (top bit set) and x shifted by sh into three words n2:n1:n0 (n2 < 2^sh <= dn).
//   With v = floor((2^128 - 1) / dn) - 2^64 one step divides a two-word u1:u0 with u1 < dn by dn: one 64 x 64 -> 128
//   multiply, one 64-bit multiply and at most two corrections; it returns the exact quotient word and remainder. Two
//   steps (n2:n1, then rem:n0) give the full quotient; the first is skipped when n2:n1 < dn (quotient < 2^64).
struct RecipU64 {
    uint64_t d = 1, dn = (uint64_t)1 << 63, v = ~(uint64_t)0;
    unsigned sh = 63;
    RecipU64() = default;
    explicit RecipU64(uint64_t div) : d(div) {
        sh = (unsigned)__builtin_clzll(div);                                   // div >= 1
        dn = div << sh;
        v = (uint64_t)(~(unsigned __int128)0 / dn - ((unsigned __int128)1 << 64));
    }
    // u1:u0 / dn for u1 < dn: quotient, remainder in r
    uint64_t step(uint64_t u1, uint64_t u0, uint64_t& r) const {
        const unsigned __int128 q = (unsigned __int128)v * u1 + (((unsigned __int128)(u1 + 1) << 64) | u0);
        uint64_t q1 = (uint64_t)(q >> 64), rr = u0 - q1 * dn;
        if (rr > (uint64_t)q) { --q1; rr += dn; }
        if (__builtin_expect(rr >= dn, 0)) { ++q1; rr -= dn; }
        r = rr;
        return q1;
    }
    unsigned __int128 div(unsigned __int128 x) const {
        const uint64_t hi = (uint64_t)(x >> 64), lo = (uint64_t)x;
        const uint64_t n2 = sh ? hi >> (64 - sh) : 0, n1 = sh ? (hi << sh) | (lo >> (64 - sh)) : hi, n0 = lo << sh;
        uint64_t r = n1, qh = 0;
        if (n2 != 0 || n1 >= dn) qh = step(n2, n1, r);
        const uint64_t ql = step(r, n0, r);
        return ((unsigned __int128)qh << 64) | ql;
    }
};

// n / d (C++ truncation toward zero), d = r.d, for |n| < 2^127
inline __int128 DivTruncBy(__int128 n, const RecipU64& r) {
    const unsigned __int128 q = r.div(n < 0 ? -(unsigned __int128)n : (unsigned __int128)n);
    return (__int128)(n < 0 ? -q : q);
}
// RoundDiv(n, d) and CeilDiv(n, d) of swe3d.cpp (d = r.d > 0; half away from zero / away from zero), same int64 casts
inline int64_t RoundDivBy(__int128 n, const RecipU64& r) {
    const unsigned __int128 h = r.d / 2;
    return n >= 0 ? (int64_t)r.div((unsigned __int128)n + h) : -(int64_t)r.div(-(unsigned __int128)n + h);
}
inline int64_t CeilDivBy(__int128 n, const RecipU64& r) {
    const unsigned __int128 h = r.d - 1;
    return n >= 0 ? (int64_t)r.div((unsigned __int128)n + h) : -(int64_t)r.div(-(unsigned __int128)n + h);
}

// DivI128By2(n, c, s) == n / ((__int128)c.d * s) for every s != 0 (no overflow of the product). Both in int64: one int64
//   division as DivI128. Else for s > 0: trunc(trunc(n / c.d) / s), which equals trunc(n / (c.d s)): for n >= 0 floor(
//   floor(n / a) / b) = floor(n / (a b)) for integers a, b >= 1, and truncation is floor of |n| with n's sign. The inner
//   division is by the reciprocal, the outer one goes through DivI128 (an int64 division when the quotient fits).
inline __int128 DivI128By2(__int128 n, const RecipU64& c, __int128 s) {
    const __int128 d = (__int128)c.d * s;
    const int64_t a = (int64_t)n, b = (int64_t)d;
    if (__builtin_expect(a == n && b == d && b != -1, 1)) return a / b;
    if (s > 0) return DivI128(DivTruncBy(n, c), s);
    return n / d;
}

} // namespace swe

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

} // namespace swe

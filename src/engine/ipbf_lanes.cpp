// IPBF cost pass (#4210): the density walk's 8-lane sums, AVX2 and its scalar twin (ipbf_lanes.h for the order).
#include "ipbf_lanes.h"

#include <cmath>

#if (defined(__x86_64__) || defined(_M_X64)) && defined(__GNUC__)
#define IPBF_X86_LANES 1
#include <immintrin.h>
#endif

namespace Ipbf {

namespace {
// ((l0 + l4) + (l2 + l6)) + ((l1 + l5) + (l3 + l7)): the AVX2 reduction's order (128-bit halves, then movehl, then lane 1)
float Reduce8(const float* l) {
    const float s0 = l[0] + l[4], s1 = l[1] + l[5], s2 = l[2] + l[6], s3 = l[3] + l[7];
    return (s0 + s2) + (s1 + s3);
}
} // namespace

LaneSums DensityLanesScalar(const float* sx, const float* sy, const float* sz, Vec3 xi, int self, const int* runs, int nr,
                            uint32_t* outK, float* outC) {
    constexpr float h = kRadius, h2 = kRadius * kRadius;
    float rl[8] = {}, gxl[8] = {}, gyl[8] = {}, gzl[8] = {};
    int cnt = 0;
    for (int r = 0; r < nr; ++r) {
        const int k0 = runs[2 * r], k1 = runs[2 * r + 1];
        for (int k = k0; k < k1; ++k) {
            if (k == self) continue;
            const int lane = (k - k0) & 7;
            const float dx = sx[k] - xi.x, dy = sy[k] - xi.y, dz = sz[k] - xi.z;
            const float r2 = dx * dx + dy * dy + dz * dz;
            if (!(r2 <= h2)) continue;
            const float t = h2 - r2;
            const float w = kPoly6Coef * t * t * t;
            rl[lane] = rl[lane] + kMass * w; // the lanes start at +0 and only grow: skipping a lane equals adding +0
            float c = 0.f;
            if (r2 > 0.f && r2 < h2) {
                const float rr = std::sqrt(r2);
                c = kSpikyCoef * (h - rr) * (h - rr) / rr;
                gxl[lane] = gxl[lane] - dx * c; // x - (+0) == x for every x: skipping equals the masked subtract
                gyl[lane] = gyl[lane] - dy * c;
                gzl[lane] = gzl[lane] - dz * c;
            }
            if (outK) outK[cnt] = (uint32_t)k;
            if (outC) outC[cnt] = c;
            ++cnt;
        }
    }
    return { Reduce8(rl), Vec3{ Reduce8(gxl), Reduce8(gyl), Reduce8(gzl) }, cnt };
}

#ifdef IPBF_X86_LANES
#define IPBF_AVX2 __attribute__((target("avx2")))
namespace {
IPBF_AVX2 inline float Hsum8(__m256 v) {
    const __m128 s = _mm_add_ps(_mm256_castps256_ps128(v), _mm256_extractf128_ps(v, 1)); // l0+l4 .. l3+l7
    const __m128 t = _mm_add_ps(s, _mm_movehl_ps(s, s));                                // (s0+s2), (s1+s3)
    return _mm_cvtss_f32(_mm_add_ss(t, _mm_shuffle_ps(t, t, 1)));                       // (s0+s2) + (s1+s3)
}
} // namespace

bool LanesAvx2Supported() {
    static const bool ok = __builtin_cpu_supports("avx2");
    return ok;
}

IPBF_AVX2 LaneSums DensityLanesAvx2(const float* sx, const float* sy, const float* sz, Vec3 xi, int self, const int* runs,
                                    int nr, uint32_t* outK, float* outC) {
    const __m256 X = _mm256_set1_ps(xi.x), Y = _mm256_set1_ps(xi.y), Z = _mm256_set1_ps(xi.z);
    const __m256 H2 = _mm256_set1_ps(kRadius * kRadius), H = _mm256_set1_ps(kRadius), zero = _mm256_setzero_ps();
    const __m256i lane = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7), selfV = _mm256_set1_epi32(self);
    __m256 rl = zero, gxl = zero, gyl = zero, gzl = zero;
    int cnt = 0;
    for (int r = 0; r < nr; ++r) {
        const int k0 = runs[2 * r], k1 = runs[2 * r + 1];
        const __m256i end = _mm256_set1_epi32(k1);
        for (int k = k0; k < k1; k += 8) {
            const __m256i idx = _mm256_add_epi32(_mm256_set1_epi32(k), lane);
            const __m256i ok = _mm256_andnot_si256(_mm256_cmpeq_epi32(idx, selfV), _mm256_cmpgt_epi32(end, idx));
            const __m256 dx = _mm256_sub_ps(_mm256_loadu_ps(sx + k), X), dy = _mm256_sub_ps(_mm256_loadu_ps(sy + k), Y),
                         dz = _mm256_sub_ps(_mm256_loadu_ps(sz + k), Z);
            const __m256 r2 = _mm256_add_ps(_mm256_add_ps(_mm256_mul_ps(dx, dx), _mm256_mul_ps(dy, dy)), _mm256_mul_ps(dz, dz));
            const __m256 in = _mm256_and_ps(_mm256_castsi256_ps(ok), _mm256_cmp_ps(r2, H2, _CMP_LE_OQ));
            const int m = _mm256_movemask_ps(in);
            if (!m) continue;
            const __m256 t = _mm256_sub_ps(H2, r2);
            const __m256 w = _mm256_mul_ps(_mm256_mul_ps(_mm256_mul_ps(_mm256_set1_ps(kPoly6Coef), t), t), t);
            rl = _mm256_add_ps(rl, _mm256_and_ps(in, _mm256_mul_ps(_mm256_set1_ps(kMass), w)));
            const __m256 gm = _mm256_and_ps(in, _mm256_and_ps(_mm256_cmp_ps(r2, zero, _CMP_GT_OQ), _mm256_cmp_ps(r2, H2, _CMP_LT_OQ)));
            const __m256 rr = _mm256_sqrt_ps(r2), hr = _mm256_sub_ps(H, rr);
            const __m256 c = _mm256_and_ps(gm, _mm256_div_ps(_mm256_mul_ps(_mm256_mul_ps(_mm256_set1_ps(kSpikyCoef), hr), hr), rr));
            // c is +0 off the mask, so a masked lane subtracts +-0 (dx finite): the lanes start at +0 and a difference is
            // -0 only from a -0 operand, so they are never -0, and x - (+-0) == x: equal to the twin's skip
            gxl = _mm256_sub_ps(gxl, _mm256_mul_ps(dx, c));
            gyl = _mm256_sub_ps(gyl, _mm256_mul_ps(dy, c));
            gzl = _mm256_sub_ps(gzl, _mm256_mul_ps(dz, c));
            if (outK || outC) {
                alignas(32) float cc[8];
                _mm256_storeu_ps(cc, c);
                for (int b = 0; b < 8; ++b)
                    if (m >> b & 1) {
                        if (outK) outK[cnt] = (uint32_t)(k + b);
                        if (outC) outC[cnt] = cc[b];
                        ++cnt;
                    }
            } else cnt += __builtin_popcount((unsigned)m);
        }
    }
    return { Hsum8(rl), Vec3{ Hsum8(gxl), Hsum8(gyl), Hsum8(gzl) }, cnt };
}
#else
bool LanesAvx2Supported() { return false; }
LaneSums DensityLanesAvx2(const float* sx, const float* sy, const float* sz, Vec3 xi, int self, const int* runs, int nr,
                          uint32_t* outK, float* outC) {
    return DensityLanesScalar(sx, sy, sz, xi, self, runs, nr, outK, outC);
}
#endif

} // namespace Ipbf

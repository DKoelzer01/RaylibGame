// ggml (MIT) int8 dot technique ported: sign/abs + maddubs. Copyright (c) 2023-2024 The ggml authors.
#include "llm/llm_kernels.h"
#include "llm/llm_quant.h"
#ifdef LLM_X86_KERNELS
#include <immintrin.h>
#include <cstring>
#define LLM_AVX512 __attribute__((target("avx2,fma,f16c,avx512f,avx512bw,avx512vl,avx512vnni")))
static LLM_AVX512 inline int32_t Hsum8(__m256i v) {
    __m256i shuf = _mm256_permute4x64_epi64(v, 0x4E);
    __m256i sum = _mm256_add_epi32(v, shuf);
    shuf = _mm256_permute4x64_epi64(sum, 0xD8);
    sum = _mm256_add_epi32(sum, shuf);
    __m128i lo = _mm256_castsi256_si128(sum);
    __m128i hi = _mm256_extracti128_si256(sum, 1);
    __m128i s128 = _mm_add_epi32(lo, hi);
    s128 = _mm_add_epi32(s128, _mm_shuffle_epi32(s128, _MM_SHUFFLE(1, 0, 3, 2)));
    s128 = _mm_add_epi32(s128, _mm_shuffle_epi32(s128, _MM_SHUFFLE(2, 3, 0, 1)));
    return _mm_cvtsi128_si32(s128);
}
static LLM_AVX512 inline float F16At(const uint8_t* p) {
    uint16_t h;
    std::memcpy(&h, p, 2);
    return _mm_cvtss_f32(_mm_cvtph_ps(_mm_cvtsi32_si128(h)));
}
// Q4_K super-block scale/min pair for sub-block `j` (0..7) of the 12 stored 6-bit fields.
static inline void GetScaleMin(const uint8_t* sc, int j, uint8_t* s, uint8_t* m) {
    if (j < 4) {
        *s = static_cast<uint8_t>(sc[j] & 63);
        *m = static_cast<uint8_t>(sc[j + 4] & 63);
    } else {
        *s = static_cast<uint8_t>((sc[j + 4] & 0xF) | ((static_cast<uint8_t>(sc[j - 4] >> 6)) << 4));
        *m = static_cast<uint8_t>((sc[j + 4] >> 4) | ((static_cast<uint8_t>(sc[j] >> 6)) << 4));
    }
}
LLM_AVX512 float Llm_DotQ8_0_Avx512(const uint8_t* wrow, uint64_t n, const void* act) {
    const LlmQ8Block* a = static_cast<const LlmQ8Block*>(act);
    float sumf = 0.0f;
    for (uint64_t b = 0; b < n / 32; ++b) {
        const uint8_t* blk = wrow + 34 * b;
        float wd = F16At(blk);
        __m256i x = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(blk + 2));
        __m256i y = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a[b].q));
        __m256i ax = _mm256_sign_epi8(x, x);
        __m256i sy = _mm256_sign_epi8(y, x);
        const __m256i zero = _mm256_setzero_si256();
        int32_t isum = Hsum8(_mm256_dpbusd_epi32(zero, ax, sy));
        sumf += (wd * a[b].d) * static_cast<float>(isum);
    }
    return sumf;
}
// Q6_K block (210 B): ql[128] at 0, qh[64] at 128, sc[16] int8 at 192, f16 d at 208.
// act = LlmQ8KBlock*; bsums[g] is the sum of q[] over group g, so the -32 offset can be
// folded into a scalar correction instead of per-lane bias.
LLM_AVX512 float Llm_DotQ6_K_Avx512(const uint8_t* wrow, uint64_t n, const void* act) {
    const LlmQ8KBlock* a = static_cast<const LlmQ8KBlock*>(act);
    float sumf = 0.0f;
    for (uint64_t b = 0; b < n / 256; ++b) {
        const uint8_t* blk = wrow + 210 * b;
        float wd = F16At(blk + 208);
        const __m256i m4 = _mm256_set1_epi8(0x0F);
        const __m256i m3 = _mm256_set1_epi8(0x30);
        const __m256i zero = _mm256_setzero_si256();
        __m256i acc = _mm256_setzero_si256();
        for (int half = 0; half < 2; ++half) {
            const uint8_t* qlp = blk + 64 * half;
            const uint8_t* qhp = blk + 128 + 32 * half;
            const int8_t* sch = reinterpret_cast<const int8_t*>(blk + 192) + 8 * half;
            const int8_t* aq = a[b].q + 128 * half;
            __m256i ql0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(qlp));
            __m256i ql1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(qlp + 32));
            __m256i qh = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(qhp));
            __m256i v[4];
            v[0] = _mm256_or_si256(_mm256_and_si256(ql0, m4), _mm256_and_si256(_mm256_slli_epi16(qh, 4), m3));
            v[1] = _mm256_or_si256(_mm256_and_si256(ql1, m4), _mm256_and_si256(_mm256_slli_epi16(qh, 2), m3));
            v[2] = _mm256_or_si256(_mm256_and_si256(_mm256_srli_epi16(ql0, 4), m4), _mm256_and_si256(qh, m3));
            v[3] = _mm256_or_si256(_mm256_and_si256(_mm256_srli_epi16(ql1, 4), m4), _mm256_and_si256(_mm256_srli_epi16(qh, 2), m3));
            for (int k = 0; k < 4; ++k) {
                // dpbusd sums 4 u8*s8 products per int32 lane; the 8 lanes of one k hold the 32 pairs of the
                // 16-element group, so lanes 0-3 belong to sch[2k] and lanes 4-7 to sch[2k+1].
                __m256i dp = _mm256_dpbusd_epi32(zero, v[k], _mm256_loadu_si256(reinterpret_cast<const __m256i*>(aq + 32 * k)));
                __m256i sv = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_set1_epi32(sch[2 * k])), _mm_set1_epi32(sch[2 * k + 1]), 1);
                acc = _mm256_add_epi32(acc, _mm256_mullo_epi32(dp, sv));
            }
        }
        int32_t isum = Hsum8(acc);
        const int8_t* sc = reinterpret_cast<const int8_t*>(blk + 192);
        int32_t bias = 0;
        for (int g = 0; g < 16; ++g) bias += static_cast<int32_t>(sc[g]) * static_cast<int32_t>(a[b].bsums[g]);
        isum -= 32 * bias;
        sumf += (wd * a[b].d) * static_cast<float>(isum);
    }
    return sumf;
}
// Q4_K block (144 B): d f16 at 0-1, dmin f16 at 2-3, sc[12] at 4-15, qs[128] at 16-143.
// act = LlmQ8KBlock*; bsums[g] is the sum of q[] over group g, so the min part is the scalar summs.
LLM_AVX512 float Llm_DotQ4_K_Avx512(const uint8_t* wrow, uint64_t n, const void* act) {
    const LlmQ8KBlock* a = static_cast<const LlmQ8KBlock*>(act);
    float sumf = 0.0f;
    for (uint64_t b = 0; b < n / 256; ++b) {
        const uint8_t* blk = wrow + 144 * b;
        float wd = F16At(blk);
        float wdmin = F16At(blk + 2);
        const uint8_t* sc = blk + 4;
        const uint8_t* qs = blk + 16;
        const int8_t* aq = a[b].q;
        const __m256i m4 = _mm256_set1_epi8(0x0F);
        const __m256i zero = _mm256_setzero_si256();
        __m256i acc = _mm256_setzero_si256();
        int32_t summs = 0;
        int is = 0;
        for (int j = 0; j < 256; j += 64) {
            uint8_t s1 = 0, m1 = 0, s2 = 0, m2 = 0;
            GetScaleMin(sc, is, &s1, &m1);
            GetScaleMin(sc, is + 1, &s2, &m2);
            __m256i qsb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(qs + 32 * (j / 64)));
            __m256i lo = _mm256_and_si256(qsb, m4);
            __m256i hi = _mm256_and_si256(_mm256_srli_epi16(qsb, 4), m4);
            __m256i dpl = _mm256_dpbusd_epi32(zero, lo, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(aq + j)));
            __m256i dph = _mm256_dpbusd_epi32(zero, hi, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(aq + j + 32)));
            acc = _mm256_add_epi32(acc, _mm256_mullo_epi32(dpl, _mm256_set1_epi32(s1)));
            acc = _mm256_add_epi32(acc, _mm256_mullo_epi32(dph, _mm256_set1_epi32(s2)));
            summs += static_cast<int32_t>(m1) * (static_cast<int32_t>(a[b].bsums[2 * is]) + static_cast<int32_t>(a[b].bsums[2 * is + 1]));
            summs += static_cast<int32_t>(m2) * (static_cast<int32_t>(a[b].bsums[2 * is + 2]) + static_cast<int32_t>(a[b].bsums[2 * is + 3]));
            is += 2;
        }
        int32_t sumi = Hsum8(acc);
        const float d = a[b].d * wd;
        const float dmin = a[b].d * wdmin;
        sumf = sumf + (d * static_cast<float>(sumi) - dmin * static_cast<float>(summs));
    }
    return sumf;
}
#endif
#ifdef RAYLIBGAME_UNIT_TESTS
#include "llm/llm_ktest.h"
TEST(LlmKernelAvx512, Q8_0Twin) {
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma") || !__builtin_cpu_supports("f16c") ||
        !__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512bw") || !__builtin_cpu_supports("avx512vl") ||
        !__builtin_cpu_supports("avx512vnni")) GTEST_SKIP() << "no AVX-512 VNNI";
    LlmKt_CheckKernel(Llm_DotQ8_0_Avx512, 8);
}
TEST(LlmKernelAvx512, Q6_KTwin) {
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma") || !__builtin_cpu_supports("f16c") ||
        !__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512bw") || !__builtin_cpu_supports("avx512vl") ||
        !__builtin_cpu_supports("avx512vnni")) GTEST_SKIP() << "no AVX-512 VNNI";
    LlmKt_CheckKernel(Llm_DotQ6_K_Avx512, 14);
}
TEST(LlmKernelAvx512, Q4_KTwin) {
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma") || !__builtin_cpu_supports("f16c") ||
        !__builtin_cpu_supports("avx512f") || !__builtin_cpu_supports("avx512bw") || !__builtin_cpu_supports("avx512vl") ||
        !__builtin_cpu_supports("avx512vnni")) GTEST_SKIP() << "no AVX-512 VNNI";
    LlmKt_CheckKernel(Llm_DotQ4_K_Avx512, 12);
}
#endif

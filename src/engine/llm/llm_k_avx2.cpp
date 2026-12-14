// ggml (MIT) int8 dot technique ported: sign/abs + maddubs. Copyright (c) 2023-2024 The ggml authors.
#include "llm/llm_kernels.h"
#include "llm/llm_quant.h"
#ifdef LLM_X86_KERNELS
#include <immintrin.h>
#include <cstring>
#define LLM_AVX2 __attribute__((target("avx2,fma,f16c")))
static LLM_AVX2 inline int32_t Hsum8(__m256i v) {
    __m128i s = _mm_add_epi32(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, _MM_SHUFFLE(1, 0, 3, 2)));
    s = _mm_add_epi32(s, _mm_shuffle_epi32(s, _MM_SHUFFLE(2, 3, 0, 1)));
    return _mm_cvtsi128_si32(s);
}
static inline void GetScaleMin(const uint8_t* sc, int j, uint8_t* s, uint8_t* m) {
    if (j < 4) {
        *s = static_cast<uint8_t>(sc[j] & 63);
        *m = static_cast<uint8_t>(sc[j + 4] & 63);
    } else {
        *s = static_cast<uint8_t>((sc[j + 4] & 0xF) | ((static_cast<uint8_t>(sc[j - 4] >> 6)) << 4));
        *m = static_cast<uint8_t>((sc[j + 4] >> 4) | ((static_cast<uint8_t>(sc[j] >> 6)) << 4));
    }
}
static LLM_AVX2 inline float F16At(const uint8_t* p) {
    uint16_t h;
    std::memcpy(&h, p, 2);
    return _mm_cvtss_f32(_mm_cvtph_ps(_mm_cvtsi32_si128(h)));
}
LLM_AVX2 float Llm_DotQ8_0_Avx2(const uint8_t* wrow, uint64_t n, const void* act) {
    const LlmQ8Block* a = static_cast<const LlmQ8Block*>(act);
    float sumf = 0.0f;
    for (uint64_t b = 0; b < n / 32; ++b) {
        const uint8_t* blk = wrow + 34 * b;
        float wd = F16At(blk);
        __m256i x = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(blk + 2));
        __m256i y = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a[b].q));
        __m256i ax = _mm256_sign_epi8(x, x);
        __m256i sy = _mm256_sign_epi8(y, x);
        __m256i p16 = _mm256_maddubs_epi16(ax, sy);
        __m256i p32 = _mm256_madd_epi16(p16, _mm256_set1_epi16(1));
        int32_t isum = Hsum8(p32);
        sumf += (wd * a[b].d) * static_cast<float>(isum);
    }
    return sumf;
}
// Same dot for a batch of tokens: four tokens share the loaded weight block, one float accumulator per token, blocks
// ascending, so y[t*yStride] stays bit-identical to Llm_DotRowsQ8_0_Scalar.
LLM_AVX2 void Llm_DotRowsQ8_0_Avx2(const uint8_t* wrow, uint64_t n, uint64_t ntok, const void* acts, float* y,
                                  uint64_t yStride) {
    const LlmQ8Block* a = static_cast<const LlmQ8Block*>(acts);
    const uint64_t nblocks = n / 32;
    for (uint64_t t = 0; t < ntok; ++t) y[t * yStride] = 0.0f;
    uint64_t t = 0;
    for (; t + 4 <= ntok; t += 4) {
        for (uint64_t b = 0; b < nblocks; ++b) {
            const uint8_t* blk = wrow + 34 * b;
            float wd = F16At(blk);
            __m256i x = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(blk + 2));
            __m256i ax = _mm256_sign_epi8(x, x);
            for (int j = 0; j < 4; ++j) {
                const LlmQ8Block& at = a[(t + j) * nblocks + b];
                __m256i yq = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(at.q));
                __m256i sy = _mm256_sign_epi8(yq, x);
                __m256i p16 = _mm256_maddubs_epi16(ax, sy);
                __m256i p32 = _mm256_madd_epi16(p16, _mm256_set1_epi16(1));
                int32_t isum = Hsum8(p32);
                y[(t + j) * yStride] += (wd * at.d) * static_cast<float>(isum);
            }
        }
    }
    for (; t < ntok; ++t) {
        for (uint64_t b = 0; b < nblocks; ++b) {
            const uint8_t* blk = wrow + 34 * b;
            float wd = F16At(blk);
            __m256i x = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(blk + 2));
            __m256i ax = _mm256_sign_epi8(x, x);
            const LlmQ8Block& at = a[t * nblocks + b];
            __m256i yq = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(at.q));
            __m256i sy = _mm256_sign_epi8(yq, x);
            __m256i p16 = _mm256_maddubs_epi16(ax, sy);
            __m256i p32 = _mm256_madd_epi16(p16, _mm256_set1_epi16(1));
            int32_t isum = Hsum8(p32);
            y[t * yStride] += (wd * at.d) * static_cast<float>(isum);
        }
    }
}
// Q6_K block (210 B): ql[128] at 0, qh[64] at 128, sc[16] int8 at 192, f16 d at 208.
// act = LlmQ8KBlock*; bsums[g] is the sum of q[] over group g, so the -32 offset can be
// folded into a scalar correction instead of per-lane bias.
LLM_AVX2 float Llm_DotQ6_K_Avx2(const uint8_t* wrow, uint64_t n, const void* act) {
    const LlmQ8KBlock* a = static_cast<const LlmQ8KBlock*>(act);
    float sumf = 0.0f;
    for (uint64_t b = 0; b < n / 256; ++b) {
        const uint8_t* blk = wrow + 210 * b;
        float wd = F16At(blk + 208);
        const __m256i m4 = _mm256_set1_epi8(0x0F);
        const __m256i m3 = _mm256_set1_epi8(0x30);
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
                __m256i p16 = _mm256_maddubs_epi16(v[k], _mm256_loadu_si256(reinterpret_cast<const __m256i*>(aq + 32 * k)));
                __m256i s = _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_set1_epi16(sch[2 * k])), _mm_set1_epi16(sch[2 * k + 1]), 1);
                acc = _mm256_add_epi32(acc, _mm256_madd_epi16(p16, s));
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
// The nibbles are unsigned (first maddubs arg), so the scale is applied per 16-element half of the sub-block.
LLM_AVX2 float Llm_DotQ4_K_Avx2(const uint8_t* wrow, uint64_t n, const void* act) {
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
        __m256i acc = _mm256_setzero_si256();
        int32_t summs = 0;
        for (int j = 0; j < 4; ++j) {
            uint8_t s0 = 0, m0 = 0, s1 = 0, m1 = 0;
            GetScaleMin(sc, 2 * j, &s0, &m0);
            GetScaleMin(sc, 2 * j + 1, &s1, &m1);
            // Sub-block 2*j takes the low nibbles of qs + 32*j, sub-block 2*j + 1 the high nibbles of the same 32 bytes.
            const __m256i q = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(qs + 32 * j));
            const __m256i lo = _mm256_and_si256(q, m4);
            const __m256i hi = _mm256_and_si256(_mm256_srli_epi16(q, 4), m4);
            acc = _mm256_add_epi32(acc, _mm256_madd_epi16(_mm256_maddubs_epi16(lo, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(aq + 64 * j))), _mm256_set1_epi16(s0)));
            acc = _mm256_add_epi32(acc, _mm256_madd_epi16(_mm256_maddubs_epi16(hi, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(aq + 64 * j + 32))), _mm256_set1_epi16(s1)));
            summs += static_cast<int32_t>(m0) * (static_cast<int32_t>(a[b].bsums[4 * j]) + static_cast<int32_t>(a[b].bsums[4 * j + 1]));
            summs += static_cast<int32_t>(m1) * (static_cast<int32_t>(a[b].bsums[4 * j + 2]) + static_cast<int32_t>(a[b].bsums[4 * j + 3]));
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
#ifdef LLM_X86_KERNELS
#include "llm/llm_ktest.h"
TEST(LlmKernelAvx2, Q8_0Twin) {
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma") || !__builtin_cpu_supports("f16c")) GTEST_SKIP() << "no AVX2";
    LlmKt_CheckKernel(Llm_DotQ8_0_Avx2, 8);
}
TEST(LlmKernelAvx2, Q6_KTwin) {
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma") || !__builtin_cpu_supports("f16c")) GTEST_SKIP() << "no AVX2";
    LlmKt_CheckKernel(Llm_DotQ6_K_Avx2, 14);
}
TEST(LlmKernelAvx2, Q4_KTwin) {
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma") || !__builtin_cpu_supports("f16c")) GTEST_SKIP() << "no AVX2";
    LlmKt_CheckKernel(Llm_DotQ4_K_Avx2, 12);
}
TEST(LlmKernelAvx2, DotRowsQ8_0RaggedTokens) {
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma") || !__builtin_cpu_supports("f16c")) GTEST_SKIP() << "no AVX2";
    const uint64_t ntokArr[] = {1, 3, 4, 5, 9};
    const uint64_t nblocksArr[] = {1, 3, 5};
    const uint64_t strideArr[] = {1, 3};
    
    for (int tIdx = 0; tIdx < 5; ++tIdx) {
        const uint64_t ntok = ntokArr[tIdx];
        for (int nbIdx = 0; nbIdx < 3; ++nbIdx) {
            const uint64_t nblocks = nblocksArr[nbIdx];
            const uint64_t n = nblocks * 32;
            for (int sIdx = 0; sIdx < 2; ++sIdx) {
                const uint64_t stride = strideArr[sIdx];
                for (int seed = 0; seed <= 3; ++seed) {
                    uint64_t lcg = static_cast<uint64_t>(seed) * 6364136223846793005ull + 1442695040888963407ull;
                    
                    // Build random weight row (34 bytes per block)
                    std::vector<uint8_t> row(static_cast<size_t>(34 * nblocks));
                    for (size_t i = 0; i < row.size(); ++i) {
                        lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                        row[i] = static_cast<uint8_t>(lcg >> 56);
                    }
                    
                    // Overwrite f16 scale (bytes 0-1 per block) to keep them finite
                    for (uint64_t b = 0; b < nblocks; ++b) {
                        lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                        uint16_t v = static_cast<uint16_t>(0x2000 + (static_cast<uint8_t>(lcg >> 56) % 0x400));
                        row[b * 34] = static_cast<uint8_t>(v & 0xFF);
                        row[b * 34 + 1] = static_cast<uint8_t>(v >> 8);
                    }
                    
                    // Build quantised activations per token
                    std::vector<LlmQ8Block> acts(static_cast<size_t>(ntok * nblocks));
                    for (uint64_t t = 0; t < ntok; ++t) {
                        std::vector<float> x(static_cast<size_t>(n));
                        for (uint64_t i = 0; i < n; ++i) {
                            lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
                            x[static_cast<size_t>(i)] = static_cast<float>(static_cast<int64_t>(lcg) / 9223372036854775808.0);
                        }
                        Llm_QuantizeQ8_0(x.data(), n, acts.data() + t * nblocks);
                    }
                    
                    // Run scalar and AVX2 kernels
                    std::vector<float> yScalar(static_cast<size_t>(ntok * stride), -1.0f);
                    std::vector<float> ySimd(static_cast<size_t>(ntok * stride), -1.0f);
                    Llm_DotRowsQ8_0_Scalar(row.data(), n, ntok, acts.data(), yScalar.data(), stride);
                    Llm_DotRowsQ8_0_Avx2(row.data(), n, ntok, acts.data(), ySimd.data(), stride);
                    
                    // Compare bit-for-bit
                    for (uint64_t t = 0; t < ntok; ++t) {
                        float f1 = yScalar[t * stride];
                        float f2 = ySimd[t * stride];
                        uint32_t u1, u2;
                        std::memcpy(&u1, &f1, sizeof(u1));
                        std::memcpy(&u2, &f2, sizeof(u2));
                        SCOPED_TRACE("ntok=" + std::to_string(ntok) + " nblocks=" + std::to_string(nblocks) +
                                     " stride=" + std::to_string(stride) + " seed=" + std::to_string(seed) + " t=" + std::to_string(t));
                        EXPECT_EQ(u1, u2);
                    }
                }
            }
        }
    }
}
#endif
#endif

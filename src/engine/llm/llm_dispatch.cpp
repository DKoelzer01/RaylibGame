// CPUID dispatch of the quant dot kernels (#3120): the kernels are header-free functions with per-function target
// attributes, so this file only picks one per call. The env cap RAYLIBGAME_LLM_ISA=scalar|avx2|avx512 is read once (the
// first Llm_IsaActive()) so a run keeps one ISA; Llm_IsaSet overrides it for the tests.
#include "llm/llm_kernels.h"
#include "llm/llm_quant.h"

#include <atomic>
#include <cstdlib>
#include <cstring>

// -1 until the first Llm_IsaActive() resolves the ISA (then the LlmIsa value).
static std::atomic<int> g_active{ -1 };

LlmIsa Llm_IsaSupported() {
#ifdef LLM_X86_KERNELS
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma") && __builtin_cpu_supports("f16c") &&
        __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl") &&
        __builtin_cpu_supports("avx512vnni")) {
        return kLlmIsaAvx512;
    }
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma") && __builtin_cpu_supports("f16c")) {
        return kLlmIsaAvx2;
    }
#endif
    return kLlmIsaScalar;
}

LlmIsa Llm_IsaActive() {
    if (g_active.load() < 0) {
        LlmIsa isa = Llm_IsaSupported();
        if (const char* e = getenv("RAYLIBGAME_LLM_ISA")) {
            if (std::strcmp(e, "scalar") == 0) {
                isa = kLlmIsaScalar;
            } else if (std::strcmp(e, "avx2") == 0) {
                if (isa > kLlmIsaAvx2) isa = kLlmIsaAvx2;
            }
            // "avx512" and anything else: no cap
        }
        g_active.store(static_cast<int>(isa));
    }
    return static_cast<LlmIsa>(g_active.load());
}

bool Llm_IsaSet(LlmIsa isa) {
    if (isa > Llm_IsaSupported()) return false;
    g_active.store(static_cast<int>(isa));
    return true;
}

float Llm_DotRowQIsa(LlmIsa isa, uint32_t quant, const uint8_t* wrow, uint64_t n, const void* act) {
    if (isa > Llm_IsaSupported()) isa = Llm_IsaSupported();
#ifdef LLM_X86_KERNELS
    if (isa == kLlmIsaAvx512) {
        if (quant == 8) return Llm_DotQ8_0_Avx512(wrow, n, act);
        if (quant == 14) return Llm_DotQ6_K_Avx512(wrow, n, act);
        if (quant == 12) return Llm_DotQ4_K_Avx512(wrow, n, act);
    } else if (isa == kLlmIsaAvx2) {
        if (quant == 8) return Llm_DotQ8_0_Avx2(wrow, n, act);
        if (quant == 14) return Llm_DotQ6_K_Avx2(wrow, n, act);
        if (quant == 12) return Llm_DotQ4_K_Avx2(wrow, n, act);
    }
#endif
    return Llm_DotRowQ(quant, wrow, n, act);
}

float Llm_DotRowQFast(uint32_t quant, const uint8_t* wrow, uint64_t n, const void* act) {
    return Llm_DotRowQIsa(Llm_IsaActive(), quant, wrow, n, act);
}

void Llm_DotRowsQ8_0_Isa(LlmIsa isa, const uint8_t* wrow, uint64_t n, uint64_t ntok, const void* acts, float* y,
                         uint64_t yStride) {
    if (isa > Llm_IsaSupported()) isa = Llm_IsaSupported();
#ifdef LLM_X86_KERNELS
    if (isa == kLlmIsaAvx512) {
        Llm_DotRowsQ8_0_Avx512(wrow, n, ntok, acts, y, yStride);
        return;
    } else if (isa == kLlmIsaAvx2) {
        Llm_DotRowsQ8_0_Avx2(wrow, n, ntok, acts, y, yStride);
        return;
    }
#endif
    Llm_DotRowsQ8_0_Scalar(wrow, n, ntok, acts, y, yStride);
}

void Llm_DotRowsQ8_0(const uint8_t* wrow, uint64_t n, uint64_t ntok, const void* acts, float* y, uint64_t yStride) {
    Llm_DotRowsQ8_0_Isa(Llm_IsaActive(), wrow, n, ntok, acts, y, yStride);
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "llm/llm_ktest.h"

TEST(LlmDispatch, AllIsasMatchTwin) {
    bool ran = false;
#ifdef LLM_X86_KERNELS
    const LlmIsa supported = Llm_IsaSupported();
    for (uint32_t quant : {8u, 12u, 14u}) {
        for (LlmIsa isa = kLlmIsaAvx2; isa <= supported; isa = static_cast<LlmIsa>(isa + 1)) {
            if (isa == kLlmIsaAvx512) {
                if (quant == 8) LlmKt_CheckKernel(Llm_DotQ8_0_Avx512, quant);
                else if (quant == 14) LlmKt_CheckKernel(Llm_DotQ6_K_Avx512, quant);
                else if (quant == 12) LlmKt_CheckKernel(Llm_DotQ4_K_Avx512, quant);
            } else if (isa == kLlmIsaAvx2) {
                if (quant == 8) LlmKt_CheckKernel(Llm_DotQ8_0_Avx2, quant);
                else if (quant == 14) LlmKt_CheckKernel(Llm_DotQ6_K_Avx2, quant);
                else if (quant == 12) LlmKt_CheckKernel(Llm_DotQ4_K_Avx2, quant);
            }
            ran = true;
        }
    }
#endif
    if (getenv("RAYLIBGAME_REQUIRE_AVX512") && Llm_IsaSupported() < kLlmIsaAvx512) {
        ADD_FAILURE() << "RAYLIBGAME_REQUIRE_AVX512 is set but this CPU has no AVX-512 VNNI";
    } else if (!ran) {
        GTEST_SKIP() << "no SIMD kernels on this CPU";
    }
}

TEST(LlmDispatch, FastMatchesTwinWhateverTheIsa) {
    // 4 Q8_0 blocks (34 B each) of LCG bytes with the f16 scale (bytes 0-1) forced to 0x2400, little-endian.
    uint64_t lcg = 20260501ull;
    const uint64_t n = 128;
    std::vector<uint8_t> row(34 * 4);
    for (size_t i = 0; i < row.size(); ++i) {
        lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
        row[i] = static_cast<uint8_t>(lcg >> 56);
    }
    for (uint64_t b = 0; b < 4; ++b) {
        uint8_t* blk = row.data() + static_cast<size_t>(b * 34);
        blk[0] = 0x00;
        blk[1] = 0x24;
    }
    std::vector<float> x(128);
    for (uint64_t i = 0; i < n; ++i) x[static_cast<size_t>(i)] = ((i * 37) % 101) / 50.0f - 1.0f;
    LlmQ8Block blocks[4];
    Llm_QuantizeQ8_0(x.data(), n, blocks);

    for (LlmIsa isa = kLlmIsaScalar; isa <= Llm_IsaSupported(); isa = static_cast<LlmIsa>(isa + 1)) {
        EXPECT_TRUE(Llm_IsaSet(isa));
        const float fast = Llm_DotRowQFast(8, row.data(), n, blocks);
        const float twin = Llm_DotRowQ(8, row.data(), n, blocks);
        uint32_t uf = 0, ut = 0;
        std::memcpy(&uf, &fast, sizeof(uf));
        std::memcpy(&ut, &twin, sizeof(ut));
        SCOPED_TRACE("isa=" + std::to_string(static_cast<int>(isa)));
        EXPECT_EQ(uf, ut);
    }
    Llm_IsaSet(Llm_IsaSupported());
    if (Llm_IsaSupported() < kLlmIsaAvx512) EXPECT_FALSE(Llm_IsaSet(kLlmIsaAvx512));
}
#endif // RAYLIBGAME_UNIT_TESTS

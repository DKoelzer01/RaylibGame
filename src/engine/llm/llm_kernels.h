#pragma once
// SIMD dot kernels for the quant rows (step 5, #3120) and their CPUID dispatch. Kernel files are header-free C-style
// functions with per-function target attributes (no per-file -mavx2): no AVX code can leak into a shared inline function.
// Each kernel is BIT-EXACT against the scalar twin Llm_DotRowQ (llm_quant.h): integer block sums are exact, the float
// accumulation order and ops are the twin's.
// The ggml (MIT, Copyright (c) 2023-2024 The ggml authors) int8 dot technique (abs/sign + maddubs) is ported here.
#include <cstdint>
#if (defined(__x86_64__) || defined(_M_X64)) && defined(__GNUC__)
#define LLM_X86_KERNELS 1
#endif
enum LlmIsa : int { kLlmIsaScalar = 0, kLlmIsaAvx2 = 1, kLlmIsaAvx512 = 2 };
LlmIsa Llm_IsaSupported();   // best ISA this CPU and OS support (CPUID); kLlmIsaScalar off x86
LlmIsa Llm_IsaActive();      // Llm_IsaSupported() capped by env RAYLIBGAME_LLM_ISA=scalar|avx2|avx512 (read once), or Llm_IsaSet
bool Llm_IsaSet(LlmIsa isa); // false and no change if isa > Llm_IsaSupported()
float Llm_DotRowQIsa(LlmIsa isa, uint32_t quant, const uint8_t* wrow, uint64_t n, const void* act); // like Llm_DotRowQ
float Llm_DotRowQFast(uint32_t quant, const uint8_t* wrow, uint64_t n, const void* act);            // with Llm_IsaActive()
// acts: ntok consecutive LlmQ8Block arrays of n/32 blocks (token t at acts + t*(n/32)); y[t*yStride] for every t.
void Llm_DotRowsQ8_0_Scalar(const uint8_t* wrow, uint64_t n, uint64_t ntok, const void* acts, float* y, uint64_t yStride);
void Llm_DotRowsQ8_0_Isa(LlmIsa isa, const uint8_t* wrow, uint64_t n, uint64_t ntok, const void* acts, float* y,
                         uint64_t yStride);
void Llm_DotRowsQ8_0(const uint8_t* wrow, uint64_t n, uint64_t ntok, const void* acts, float* y, uint64_t yStride);
// Kernels. wrow: weight row bytes (Q8_0 34 B/32 elems, Q6_K 210 B/256, Q4_K 144 B/256); n multiple of the block size;
// act: LlmQ8Block* (Q8_0) or LlmQ8KBlock* (Q6_K, Q4_K).
#ifdef LLM_X86_KERNELS
float Llm_DotQ8_0_Avx2(const uint8_t* wrow, uint64_t n, const void* act);
float Llm_DotQ6_K_Avx2(const uint8_t* wrow, uint64_t n, const void* act);
float Llm_DotQ4_K_Avx2(const uint8_t* wrow, uint64_t n, const void* act);
float Llm_DotQ8_0_Avx512(const uint8_t* wrow, uint64_t n, const void* act);
float Llm_DotQ6_K_Avx512(const uint8_t* wrow, uint64_t n, const void* act);
float Llm_DotQ4_K_Avx512(const uint8_t* wrow, uint64_t n, const void* act);
void Llm_DotRowsQ8_0_Avx2(const uint8_t* wrow, uint64_t n, uint64_t ntok, const void* acts, float* y, uint64_t yStride);
void Llm_DotRowsQ8_0_Avx512(const uint8_t* wrow, uint64_t n, uint64_t ntok, const void* acts, float* y,
                            uint64_t yStride);
#endif

---
id: core.subsystem-llm-cpu-kernels
title: LLM runtime CPU kernels: per-function target attributes, exact integer sums, thread-independent results
kind: subsystem
area: core
topics: [llm, simd, determinism]
sources: ["src/engine/llm/llm_dispatch.cpp:Llm_IsaSupported", "src/engine/llm/llm_ktest.h:LlmKt_CheckKernel", "src/engine/llm/llm_k_avx2.cpp:Llm_DotQ8_0_Avx2", "src/engine/llm/llm_quant.cpp:DotQ8_0Block", "#3120", "#3598"]
paths: [src/engine/llm/llm_kernels.h, src/engine/llm/llm_k_avx2.cpp, src/engine/llm/llm_k_avx512.cpp, src/engine/llm/llm_dispatch.cpp, src/engine/llm/llm_pool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-core-infra-prog-cards-3893f
status: draft
---
- SIMD dot kernels carry `__attribute__((target("avx2,fma,f16c")))` per function, no per-file -mavx2, so no AVX code leaks into shared inline functions. CPUID dispatch is
  `Llm_IsaSupported()`; the env var `RAYLIBGAME_LLM_ISA=scalar|avx2|avx512` caps it.
- Kernels are bit-exact against the scalar twin `Llm_DotRowQ`: integer block sums are exact (maddubs/madd or vpdpbusd; Q6_K minus-32 via bsums), the float step is the twin's
  mul-then-add. Tests compare raw float bits with `LlmKt_CheckKernel`. A Hsum8 variant using permute4x64 doubled lanes: keep extract-hi + add + two shuffles.
- `LlmPool`: the caller plus threads-1 workers, an atomic row-chunk counter, priority set by each worker on its own thread. Each row is computed by one thread, so results do not
  depend on thread count.
- Unit-test files are found by a line starting exactly `#ifdef RAYLIBGAME_UNIT_TESTS`; `#if defined(RAYLIBGAME_UNIT_TESTS) && ...` builds zero tests and code_worker still reports
  tests_pass ("0 tests ran" in the output tail).
- Q8_0 rows are 34-byte blocks (f16 scale + 32 int8 weights). `Llm_DotQ8_0_Avx2` processes one block per loop iteration, no unroll: the per-block float chain (f16 scale -> multiply -> accumulate into sumf) is a serial dependency across iterations, so short rows have little work to overlap; motivation #3598 (prefill over target).
- Bit-identity contract: the integer part is exact - `isum` is the exact int32 dot of the block's 32 int8 pairs. The per-block float step is three roundings in this order: `(f16(wd) * act.d)`, `* (float)isum`, `sumf +=` - identical in the scalar twin (`DotQ8_0Block`) and the SIMD kernel. Token-blocking (batching tokens) preserves bits: each element's block order and roundings are unchanged. What breaks identity: reordering the per-block roundings, FMA contraction (off: `-ffp-contract=off` in CMakeLists.txt), or changing the int32 reduction.

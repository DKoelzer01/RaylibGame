---
id: core.subsystem-llm-cpu-kernels
title: LLM runtime CPU kernels: per-function target attributes, exact integer sums, thread-independent results
kind: subsystem
area: core
topics: [llm, simd, determinism]
sources: ["src/engine/llm/llm_dispatch.cpp:Llm_IsaSupported", "src/engine/llm/llm_ktest.h:LlmKt_CheckKernel", "#3120"]
paths: [src/engine/llm/llm_kernels.h, src/engine/llm/llm_k_avx2.cpp, src/engine/llm/llm_k_avx512.cpp, src/engine/llm/llm_dispatch.cpp, src/engine/llm/llm_pool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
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

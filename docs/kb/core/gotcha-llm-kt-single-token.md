---
id: core.gotcha-llm-kt-single-token
title: LlmKt_CheckKernel checks one weight row against one activation vector: no multi-token, KV-cache or sampling check
kind: gotcha
area: core
topics: [llm, kernels, tests]
sources: ["src/engine/llm/llm_ktest.h:LlmKt_CheckKernel", "src/engine/llm/llm_quant.cpp:Llm_DotRowQ"]
paths: [src/engine/llm/llm_ktest.h, src/engine/llm/llm_quant.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 b5066816 kb-corecards-3893i review
status: draft
---
**What it checks.** LlmKt_CheckKernel(fn, quant) (src/engine/llm/llm_ktest.h, compiled only under RAYLIBGAME_UNIT_TESTS) loops over a fixed array of block counts and seeds 0 to 15. Each case builds one LCG-random weight row (scale fields forced finite) and one float activation vector (seed variants: scaled, one-hot, all ones), quantises the activations (Llm_QuantizeQ8_0 for quant 8, else Llm_QuantizeQ8_K), calls the kernel once, and requires the result bits to equal the scalar Llm_DotRowQ result (EXPECT_EQ on the raw uint32).

**What it does not check.** Several tokens, KV cache, sampling, a decode loop, thread splitting, or any state across calls. A dot kernel that passes can still be wrong in a decode loop: test those separately. Kernel background: core.subsystem-llm-cpu-kernels.

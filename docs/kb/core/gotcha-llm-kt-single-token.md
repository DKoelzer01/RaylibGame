---
id: core.gotcha-llm-kt-single-token
title: LlmKt_CheckKernel checks ONE token only: no multi-token, KV-cache or sampling check
kind: gotcha
area: core
topics: [llm, kernels, tests]
sources: ["src/engine/llm/llm_ktest.h:LlmKt_CheckKernel", "src/engine/llm/llm_quant.cpp:Llm_DotRowQ", "#3598"]
paths: [src/engine/llm/llm_ktest.h, src/engine/llm/llm_quant.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-layout-core-3893i-s2
status: draft
---
**What it checks.** LlmKt_CheckKernel (src/engine/llm/llm_ktest.h, unit-test-only code) compares ONE token's output: it builds one LCG weight row (seeds 0..15, block counts from a fixed array) and one float activation vector, quantises the row with Llm_QuantizeQ8_0 / Llm_QuantizeQ8_K, calls the kernel fn once, and compares the raw uint32 result bit-for-bit against the Llm_DotRowQ scalar reference (memcpy to uint32, SCOPED_TRACE, EXPECT_EQ).

**What it does NOT check.** Multi-token decode, KV cache, sampling, or any state across calls - a kernel that is correct for one token can still be wrong in a decode loop. A new kernel needs its own multi-token test. See core.subsystem-llm-cpu-kernels.

**Recipe (session experience from #3598, not code-verified).** When adding a kernel, extend the existing per-file ISA guard pattern rather than adding a new guard; the helper's shape (fixed seeds, scalar reference, bit comparison) is the template.

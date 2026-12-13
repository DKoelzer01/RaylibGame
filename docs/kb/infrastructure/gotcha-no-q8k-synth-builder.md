---
id: infrastructure.gotcha-no-q8k-synth-builder
title: "No synthetic Q8_K-family weight builder: the bit-identity tests build raw LCG rows"
kind: gotcha
area: infrastructure
topics: [llm, quantization, unit-tests, bit-identity]
sources: ["src/engine/llm/llm_model.cpp:MatMat_SynthQ8", "src/engine/llm/llm_pool.cpp:MatVecEqualsSerial", "src/engine/llm/llm_quant.h"]
paths: [src/engine/llm/llm_model.cpp, src/engine/llm/llm_pool.cpp, src/engine/llm/llm_quant.h]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**Q8_0 only.** The unit-test synthetic builders in llm_model.cpp (MatMat_SynthQ8, MatMat_SynthX, in the unit-test block) build Q8_0 (quant 8) rows only.

**K-family rows built inline.** No named builder exists for the K-family quants 12 (Q4_K) and 14 (Q6_K) (llm_quant.h): the tests that exercise them (LlmPool.MatVecEqualsSerial, llm_pool.cpp) build rows inline as raw LCG bytes in the layout Llm_DequantRow expects, overwriting the f16 scale fields with a valid positive value at fixed offsets inside each row.

**Bytes need not be valid quantisations.** Bit-identity comparisons (Llm_MatMat vs per-token Llm_MatVec) work on those bytes because both paths read the same layout; the rows need not be valid quantisations. No test builds genuinely valid K rows (correct group sums and scales).

**Consequence.** A MatMat bit-identity test for quant 12/14 cannot reuse MatMat_SynthQ8 as-is; either extend it with a K-family branch or build the rows inline as llm_pool.cpp does.

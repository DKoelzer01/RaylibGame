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
**Weight and activation builders differ.** In llm_model.cpp's unit-test block, MatMat_SynthQ8(rows, rowLen, std::vector<uint8_t>* wbuf) builds Q8_0 (quant 8) weight rows. MatMat_SynthX(rowLen, n, std::vector<float>* xbuf) builds float activations, not Q8_0 rows: the test's X side stays float and is quantised inside Llm_MatMat on each call.

**K-family rows built inline.** No named builder exists for the K-family quants 12 (Q4_K) and 14 (Q6_K) (llm_quant.h): the tests that exercise them (LlmPool.MatVecEqualsSerial, llm_pool.cpp) build rows inline as raw LCG bytes in the K-family block layout, overwriting the f16 scale fields with a fixed small value at fixed offsets inside each row.

**Bytes need not be valid quantisations.** Bit-identity comparisons (pooled vs serial, Llm_MatMat vs per-token Llm_MatVec) work on such bytes because both sides read the same layout. The tests that build K-family rows (LlmPool.MatVecEqualsSerial) use raw bytes, not genuinely valid quantisations.

**Consequence.** A MatMat bit-identity test for quant 12/14 cannot reuse MatMat_SynthQ8 as-is; either extend it with a K-family branch or build the rows inline as llm_pool.cpp does.

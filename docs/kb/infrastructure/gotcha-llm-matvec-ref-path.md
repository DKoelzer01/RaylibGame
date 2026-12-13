---
id: infrastructure.gotcha-llm-matvec-ref-path
title: Llm_MatVec's reference path has no shared dot helper: a batched kernel must copy the scalar loop
kind: gotcha
area: infrastructure
topics: [llm, local-models, quantization]
sources: ["src/engine/llm/llm_model.cpp:Llm_MatVec", "#926", "#3598"]
paths: [src/engine/llm/llm_model.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 9d5cc0dc kb-core-infra-cards-3893c
status: draft
---
`Llm_MatVec` (src/engine/llm/llm_model.cpp) has two paths that must stay numerically identical. The twin (quantised) path quantises rows with `Llm_QuantizeQ8_0` / `Llm_QuantizeK` and accumulates per row with `Llm_DotRowQFast`; the reference path dequantises with `Llm_DequantRow` and accumulates inline (`acc += row[i] * x[i]`) - there is no shared reference-path dot helper. A bit-identical batched kernel (`Llm_MatMat`, #3598) must reproduce the reference scalar loop exactly: same dequant, same accumulation order, same rounding.

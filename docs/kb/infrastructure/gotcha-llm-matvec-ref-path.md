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
`Llm_MatVec` (src/engine/llm/llm_model.cpp) has two paths that must stay numerically identical. The twin (quantised) path quantises rows with `Llm_QuantizeQ8_0` (quant 8) or `Llm_QuantizeQ8_K` (12 and 14) and accumulates per row with `Llm_DotRowQFast`; the reference path (also taken for other quants under the twin flag) dequantises with `Llm_DequantRow` and accumulates inline (`acc += row[i] * x[i]`) - there is no shared reference-path dot helper. A bit-identical batched kernel (the #3598 token-by-token prefill work) must reproduce the reference scalar loop exactly: same dequant, same accumulation order, same rounding.

---
id: infrastructure.gotcha-train-rmsnorm-raw-row
title: "TrainRmsNormGrad takes the pre-norm row, and the layer cache has no attn-norm input"
kind: gotcha
area: infrastructure
topics: [llm, training]
sources: ["src/engine/llm/llm_train.cpp:TrainRmsNormGrad", "src/engine/llm/llm_train.h:LlmTrainLayerCache", "src/engine/llm/llm_train.cpp:TrainAttnHalfBackward", "#3205"]
paths: [src/engine/llm/llm_train.cpp, src/engine/llm/llm_train.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
TrainRmsNormGrad(x, ...) (src/engine/llm/llm_train.cpp) derives r = 1/sqrt(mean(x^2)+eps) from x, so x must be the row BEFORE the norm. LlmTrainLayerCache keeps the attn-norm output (xn) but not its input; passing xn takes r from the normed row (near 1 when the norm weights are near 1), so the input gradient is wrong while that layer's own adapter gradients still look right; earlier layers inherit the error. TrainAttnSeqBackward therefore takes hIn (the embedding rows, or the previous layer's hOut) from the caller, as does the per-position TrainAttnHalfBackward (unit-test block only) with its hRow. TrainRmsNormGrad also ACCUMULATES into dx: for an in-place backward use TrainHeadNormBack's zeroed temp, never dx == dy.

---
id: infrastructure.gotcha-train-rmsnorm-raw-row
title: "TrainRmsNormGrad takes the pre-norm row, and the train cache has no attn-norm input"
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
TrainRmsNormGrad(x, ...) (src/engine/llm/llm_train.cpp) derives r = 1/sqrt(mean(x^2)+eps) from x, so x must be the row BEFORE the norm. LlmTrainLayerCache keeps the attn-norm output (xn) but not its input; passing xn gives r near 1 and an input gradient that is wrong by a near-constant factor, while the adapter weight gradients still look right. TrainAttnHalfBackward therefore takes hRow (the embedding row, or the previous layer's hOut) from the caller, and TrainAttnSeqBackward takes hIn. TrainRmsNormGrad also ACCUMULATES into dx: for an in-place backward use TrainHeadNormBack's zeroed temp, never dx == dy.

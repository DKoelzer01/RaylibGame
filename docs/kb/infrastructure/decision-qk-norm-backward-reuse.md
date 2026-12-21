---
id: infrastructure.decision-qk-norm-backward-reuse
title: "QK-norm backward reuses TrainRmsNormGrad instead of a new TrainQkNormBackward helper"
kind: decision
area: infrastructure
topics: [llm, training]
sources: ["kb proposal #1654", "#3205", "src/engine/llm/llm_train.cpp:TrainRmsNormGrad", "src/engine/llm/llm_train.cpp:TrainHeadNormBack"]
paths: [src/engine/llm/llm_train.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1654
status: draft
---
What: the trainer's per-head QK-norm backward reuses TrainRmsNormGrad rather than a dedicated helper: dx_i = r*(w_i*dy_i - x_i*r^2*(sum_j w_j*dy_j*x_j)/n) with r = 1/sqrt(mean(x^2)+eps) is exactly TrainRmsNormGrad (src/engine/llm/llm_train.cpp) at dw=nullptr - the trainable set is adapter A/B only (LlmTrainGrads carries no norm-weight gradients), so the norm weights stay frozen.
How: TrainHeadNormBack (src/engine/llm/llm_train.cpp) wraps it for the in-place per-head backward - x is the cached pre-norm row (LlmTrainLayerCache qPre/kPre), dy moves through a zeroed temp and dx overwrites it in place; TrainAttnSeqBackward calls it after the TrainRopeGrad undo loops and TrainAttnHalfBackward per position; the qNorm/kNorm refusals in both and the up-front loop in Llm_TrainBackward are gone (unit test LlmTrain.QNormBackwardAccepted runs the norm path instead of refusing).
Where: kb proposal #1654 (2026-12-16, the #3205 retry); not in docs/notes/decisions.md. The dx and dw formulas are guarded by the central-difference unit test LlmTrain.RmsNormGradFiniteDiff.

---
id: infrastructure.gotcha-qnorm-backward-rejected
title: "QK-norm backward: implemented since PR #4572, but norms-off fixtures hide q/k-path gradient bugs"
kind: gotcha
area: infrastructure
topics: [llm, training, tests]
sources: ["#1662", "PR #4572", "src/engine/llm/llm_train.cpp:TrainHeadNormBack", "src/engine/llm/llm_train.h:LlmTrainLayerCache", "src/engine/llm/llm_synth.cpp:Synth_Rbm"]
paths: [src/engine/llm/llm_train.cpp, src/engine/llm/llm_train.h, src/engine/llm/llm_synth.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1662
status: draft
---
QK-norm backward is implemented, not rejected: PR #4572 removed the Llm_TrainBackward guard on layers carrying qNorm/kNorm (llm_train.cpp). Llm_TrainForward and AttnTestReplay cache the pre-norm q/k rows in LlmTrainLayerCache.qPre/kPre (llm_train.h), empty when the layer has no norms. TrainHeadNormBack undoes the per-head RMSNorm via TrainRmsNormGrad, through a zeroed temp copied back because TrainRmsNormGrad accumulates into dx; norm weights are frozen, so no dw. TrainAttnSeqBackward and TrainAttnHalfBackward call it. The trap: Synth_Rbm (llm_synth.cpp) writes no q_norm/k_norm tensors, so fixture models run with norms off, where proposal #1662 reports a saturating attention softmax; AttnSeqFiniteDiff then silently skips a check when the analytic gradient and the finite-difference delta are both below 1e-6, so a q/k-path gradient bug stays invisible unless the test sets qNorm/kNorm itself, as LlmTrain.QNormCachePopulated and LlmTrain.QNormBackwardAccepted do.

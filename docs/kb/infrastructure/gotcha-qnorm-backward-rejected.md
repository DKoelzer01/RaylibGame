---
id: infrastructure.gotcha-qnorm-backward-rejected
title: "QK-norm loads and runs forward, but Llm_TrainBackward rejects any layer carrying qNorm or kNorm"
kind: gotcha
area: infrastructure
topics: [llm, training, tests]
sources: ["src/engine/llm/llm_model.cpp", "src/engine/llm/llm_forward.cpp", "src/engine/llm/llm_train.cpp", "src/engine/llm/llm_synth.cpp"]
paths: [src/engine/llm/llm_model.cpp, src/engine/llm/llm_forward.cpp, src/engine/llm/llm_train.cpp, src/engine/llm/llm_synth.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 976d6569 kb-infra-cards-3893j
status: draft
---
Llm_ModelLoad (src/engine/llm/llm_model.cpp) reads the optional keys attn_q_norm.weight and attn_k_norm.weight into LlmLayer::qNorm and kNorm. The forward paths apply them per head: Llm_ForwardToken, Llm_ForwardSeqNoCache and Llm_ForwardPrefill (llm_forward.cpp), and Llm_TrainForward (llm_train.cpp), each rmsnorm every head's q and k rows with the same headDim-length weight. The backward refuses instead: Llm_TrainBackward returns false up front when any layer carries non-empty qNorm or kNorm, and TrainAttnSeqBackward repeats the guard. So an .rbm that carries QK-norm loads and runs forward, and Llm_TrainBackward returns false for it. Synth_Rbm (llm_synth.cpp) writes attn_norm, ffn_norm and output_norm tensors.

---
id: infrastructure.test-map-synth-rbm-fixture
title: Synth_Rbm is the tiny-model fixture for llm unit tests; seed 7 pairs with the adapter and trainer tests
kind: test-map
area: infrastructure
topics: [llm, tests, fixtures]
sources: ["src/engine/llm/llm_synth.cpp:Synth_Gguf", "src/engine/llm/llm_convert.h:Synth_Rbm", "src/engine/llm/llm_adapter.cpp:Synth_Rba", "src/engine/llm/llm_train.cpp:Llm_TrainInit", "#3205"]
paths: [src/engine/llm/llm_synth.cpp, src/engine/llm/llm_convert.cpp, src/engine/llm/llm_model.cpp, src/engine/llm/llm_train.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
Synth_Rbm(seed, out, err) (llm_convert.h, defined in llm_synth.cpp) is Synth_Gguf then Rbm_ConvertGguf. Standard setup: Synth_Rbm, then Rbm_Parse(data, size, verifyData, file, err) (llm_format.h; the trainer test passes true, the model tests false), then Llm_ModelLoad(file, model, err).

The shape is seed-independent: Synth_Gguf hard-codes the dimensions (two layers, GQA - fewer kv heads than heads - and a small vocab); the seed only changes the weight bytes. Seed 7 is the adapter and trainer standard: LlmLora.RbaRoundTrip pairs Synth_Rbm(7) with Synth_Rba(7, 2); LlmTrain.ForwardMatchesTokenLoop and LlmModel.ScaleKeysLoadAndFfnDerive load Synth_Rbm(7); aievalgen.cpp builds its adapter pair on seed 7. Seed 1 serves the model, forward and scheduler fixtures.

Quantisation: embd/q/k/v/o/gate/up are Q8_0, ffn_down is Q6_K on layer 0 and Q4_K on layer 1 (not Q8_0), norms f32; LlmModel.LoadSynth pins the dims and the two down quant ids. No qNorm/kNorm tensors, no biases, no scale meta keys: attnScale stays 0.0 (forward then uses 1/sqrt(headDim)) and embScale/residScale/logitScale stay 1.0 - pinned by LlmModel.ScaleKeysLoadAndFfnDerive. So a test built only on this fixture cannot catch a missing residScale factor: the training forward adds m.residScale * the block output to the residual stream and each backward scales that projection's gradient by it (llm_train.cpp).

Trainer tests needing a nonzero LoRA B must fill it: Llm_TrainInit (llm_train.cpp) draws A from its PRNG but zeroes b; LlmTrain.ForwardMatchesTokenLoop fills every B from one fixed-seed LCG. Changing a dimension in Synth_Gguf breaks the fixtures: see infrastructure.invariant-synth-context-length-pinned.

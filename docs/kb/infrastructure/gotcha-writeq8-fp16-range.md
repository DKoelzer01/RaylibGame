---
id: infrastructure.gotcha-writeq8-fp16-range
title: WriteQ8Tensor's f16 scale range bounds the Synth_Rbm weights
kind: gotcha
area: infrastructure
topics: [llm, quant, synth-fixture, training]
sources: ["src/engine/llm/llm_synth.cpp:WriteQ8Tensor", "src/engine/llm/llm_quant.cpp:DequantQ8_0", "src/engine/llm/llm_train.cpp:AttnTestLossD", "#3205"]
paths: [src/engine/llm/llm_synth.cpp, src/engine/llm/llm_quant.cpp, src/engine/llm/llm_train.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-infra-cards-3893m
status: draft
---
WriteQ8Tensor (llm_synth.cpp) fills each 34-byte block with random bytes, then overwrites bytes 0-1 with the f16 scale 0x2000 + (SynthNext % 0x1000) — bits 0x2000..0x2FFF, which decode to d in [2^-7, about 0.125). WriteQ6Tensor and WriteQ4Tensor use the same range for their scale fields. DequantQ8_0 (llm_quant.cpp) computes w = d * q over int8 q, so every weight of a Q8_0 tensor in Synth_Rbm satisfies |w| < 16. The double training replica AttnTestLossD (llm_train.cpp) reads base rows through Llm_DequantRow and accumulates in double. See infrastructure.test-map-synth-rbm-fixture for which tensors are Q8_0.

---
id: infrastructure.contract-synth-rba-nonzero-lora
title: "Synth_Rba always writes non-zero lora_b at fixed scale 0.5: never a zero-delta adapter"
kind: contract
area: infrastructure
topics: [llm, adapter, synth-fixture, lora]
sources: ["src/engine/llm/llm_adapter.cpp:Synth_Rba", "src/engine/llm/llm_forward.cpp:RowsWithFileLoadedAdapter", "src/engine/llm/llm_forward.cpp:MakeFixedAdapter", "src/engine/llm/llm_forward.cpp:ZeroBCopy", "#1678"]
paths: [src/engine/llm/llm_adapter.cpp, src/engine/llm/llm_forward.cpp]
confidence: code-verified
verified: 2026-12-17 1534994a lw23-kb-card-1678
status: draft
supersedes: []
---
Synth_Rba (src/engine/llm/llm_adapter.cpp) builds a .rba adapter with a hard-coded scale of 0.5f: scale is a local constant inside the function, not a parameter. For every layer and every slot (q, k, v, o, gate, up, down) it writes lora_a with dims {rowLen, rank} and lora_b with dims {rank, rows} as f32 tensors (kRbmF32), filling every element from an xorshift64 PRNG seeded from the function's seed argument; the generated values lie in [-0.05, 0.05]. So B is never zero: unlike a typical LoRA init (B = 0), a loaded Synth_Rba adapter always changes the forward output in principle. The LoRA delta is y += scale * B (A x) (ZeroBCopy comment, src/engine/llm/llm_forward.cpp). TEST_F(LlmForward, RowsWithFileLoadedAdapter) proves it on the ctx-128 fixture (Synth_Rbm seed 1): Synth_Rba(1, 2) loaded via Llm_AdapterLoad moves the rows output on tokens {259, 264, 10} by maxDiff > 1e-6 versus the base run. Tests that need a larger delta do not rescale Synth_Rba; they build their own adapter: MakeFixedAdapter (default ad.scale = 0.5f) with ad.scale = 8.0f set by the caller (MaskedNonZeroAdapterChangesGreedyOutput), or ZeroBCopy, which replaces every B matrix with f32 zeros for an exactly-zero delta (MaskedZeroBAdapterMatchesBaseOutput). See infrastructure.gotcha-synth-rba-base-hash-pins-unpatched-base for the base-hash constraint on Synth_Rba.

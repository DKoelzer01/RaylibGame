---
id: infrastructure.contract-lora-adapter-flat-layout
title: "LlmTrainMat a/b flat order matches the .rba lora_a/lora_b tensors: export is a byte copy, no transpose"
kind: contract
area: infrastructure
topics: [llm, training, lora, rba]
sources: ["src/engine/llm/llm_train.h", "src/engine/llm/llm_train.cpp", "src/engine/llm/llm_adapter.h", "src/engine/llm/llm_adapter.cpp", "src/engine/llm/llm_format.h", "src/engine/llm/llm_trainexport.cpp"]
paths: [src/engine/llm/llm_train.h, src/engine/llm/llm_train.cpp, src/engine/llm/llm_adapter.h, src/engine/llm/llm_adapter.cpp, src/engine/llm/llm_format.h, src/engine/llm/llm_trainexport.cpp]
confidence: code-verified
verified: 2026-12-15 81c9f940 kb-infra-cards-3893zy
status: draft
supersedes: []
---
LlmTrainMat (src/engine/llm/llm_train.h) stores the per-slot masters: a is rank x inDim row-major f32 (element (i,c) at a[i*inDim + c]) and b is outDim x rank row-major (b[o*rank + i]); TrainLoraFwd (src/engine/llm/llm_train.cpp) dots those indices. The .rba file holds the same flat order: Rba_Write (src/engine/llm/llm_adapter.h) documents lora_a dims {inDim, rank} and lora_b dims {rank, outDim}, and dims[0] is the row length (src/engine/llm/llm_format.h, Rbm_TensorBytes), so lora_a is rank rows of inDim elements and lora_b is outDim rows of rank elements. Llm_AdapterLoad (src/engine/llm/llm_adapter.cpp) checks rowLen and rows against the base matrices and rejects rank outside 1..256. LlmTrainExport (src/engine/llm/llm_trainexport.cpp) memcpy's mat.a and mat.b into tensors with those dims and calls Rba_Write: exporting the f32 masters is a byte copy, not a transpose.

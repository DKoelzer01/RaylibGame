---
id: infrastructure.subsystem-trader-training-pieces
title: "Where the trader adapter training pieces live: the repo consumers and what stays outside"
kind: subsystem
area: infrastructure
topics: [llm, adapters, trader, training, data-pipeline]
sources: ["src/engine/llm/llm_adapter.h", "src/engine/llm/llm_lora.cpp", "src/engine/llm/llm_adapter.cpp", "tools/llm/rbmconvert.cpp", "tools/llm/llmrun.cpp", "resources/ai/evals/README.md", "docs/notes/decisions.md", "docs/project/design/model-runtime.md"]
paths: [src/engine/llm/llm_adapter.h, tools/llm/rbmconvert.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-14 3a987eda kb-llm-infra-cards-3893j
status: draft
---
**The repo carries the consumers, not the finished training.** The trader adapter pipeline is split: data generation and production training run outside the repo, and the repo holds the runtime, the validator and grammar twins, the converter, the eval tools and an unfinished in-repo trainer skeleton (below).

**Data generation on deweyserver.** The datagen validator for trader replies lives on deweyserver (datagen/trader), outside the repo (docs/project/design/model-runtime.md names it; it is the third twin of the reply-text rules, see core.contract-trader-reply-text). Text written by Claude is eval material only (resources/ai/evals/README.md front matter: "eval material only, never a training target").

**Training is outside the repo (design intent).** Ruling D6 in docs/notes/decisions.md: training on the PC, in a container or a self-contained environment outside the repo; data generation runs at night, and training takes 1-2 h windows. Design intent stands; the in-repo trainer skeleton (#3205) described below is the exception.

**Repo consumers and tools.** Repo consumers: Ai_ParseTradeText / Ai_ValidateTradeReply (aivalidate_trade.cpp), AiGrammar_TradeText (aigrammar.cpp), and the schema-registry check AiSchema_CheckLine (aischema.cpp). Tools: llmrun check <schema-id> <file.jsonl> validates every JSONL line against a registered schema id (e.g. trade_reply); llmrun eval <model.rbm> runs the eval cases, default --cases resources/ai/evals/trader-v1.jsonl.

**Finished adapter enters as .rba.** A finished adapter enters the repo as an .rba: Rba_ConvertGgufLora (llm_adapter.h) or rbmconvert --lora in.gguf --base base.rbm out.rba (rbmconvert.cpp), then Llm_AdapterLoad. The binding is enforced at the format layer: Rba_Write (llm_adapter.h) stores meta rba.base_hash, and Llm_AdapterLoad fails with "adapter is for a different base model" when it differs from the caller-supplied hash (Llm_ModelHash of the base .rbm). The only production consumer that passes an adapter is AiEval_EngineLoad (src/engine/llm/aievalgen.cpp, llmrun eval with --adapter); the game engine path never loads an adapter: LlmEngineLoad (src/space/llm.cpp) loads only the base .rbm, so a mismatched adapter cannot turn a game model off.

**Eval set is measuring material only.** The eval set is measuring material only, never a training target - resources/ai/evals/README.md says so (AI integration plan 2.5).

**An in-repo trainer skeleton exists (#3205); inference applies adapters.** src/engine/llm/llm_train.cpp defines Llm_TrainInit (f32 master weights for the adapter A and B, seeded init), Llm_TrainCrossEntropy and Llm_TrainAdam; the unit tests LlmTrain.CrossEntropyMatchesHand and LlmTrain.AdamMovesDownhill check the first two. llm_train.h also declares Llm_TrainBackward and Llm_TrainStep (declared, not defined: no definitions exist yet); Llm_TrainForward is defined in llm_train.cpp with file-local helpers TrainLoraFwd (the adapter delta over the f32 masters, same operation order as Llm_MatVec) and TrainLoraGrad (the accumulating backward helper: infrastructure.gotcha-lora-backward) with the structs LlmTrainMat, LlmTrainState, LlmTrainGrad, LlmTrainGrads, LlmTrainCache and LlmTrainLayerCache (per-member sizes in the header comments). Llm_LoraAdd (src/engine/llm/llm_lora.cpp) adds y += scale*B(A x) per slot. Llm_AdapterLoad (src/engine/llm/llm_adapter.cpp) checks rba.kind, rba.version, base_hash (mismatch -> "adapter is for a different base model"), rank in 1..256, finite scale, tensor shapes against the base matrix, quant f32/f16/Q8_0, pair completeness, and that every tensor is consumed. Tensors are named blk.<layer>.<slot>.lora_a/.lora_b, slot in q k v o gate up down. Synth_Rba builds a synthetic adapter for tests. Rba_ConvertGgufLora maps GGUF attn_q/attn_k/attn_v/attn_output/ffn_gate/ffn_up/ffn_down to those slots; scale = alpha/rank, alpha from kv adapter.lora.alpha (default rank).

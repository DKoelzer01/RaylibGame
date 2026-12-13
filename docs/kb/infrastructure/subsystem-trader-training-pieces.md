---
id: infrastructure.subsystem-trader-training-pieces
title: "Where the trader adapter training pieces live: the repo consumers and what stays outside"
kind: subsystem
area: infrastructure
topics: [llm, adapters, trader, training, data-pipeline]
sources: ["src/engine/llm/llm_adapter.h", "src/engine/llm/llm_lora.cpp", "src/engine/llm/llm_adapter.cpp", "tools/llm/rbmconvert.cpp", "tools/llm/llmrun.cpp", "resources/ai/evals/README.md", "docs/notes/decisions.md", "docs/project/design/model-runtime.md"]
paths: [src/engine/llm/llm_adapter.h, tools/llm/rbmconvert.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-13 kb-core-infra-prog-cards-3893f
status: draft
---
**The repo carries the consumers, not the training.** The trader adapter pipeline is split: data generation and training run outside the repo, and the repo holds the runtime, the validator and grammar twins, the converter and the eval tools.

**Data generation on deweyserver.** The datagen validator for trader replies lives on deweyserver (datagen/trader), outside the repo (docs/project/design/model-runtime.md names it; it is the third twin of the reply-text rules, see core.contract-trader-reply-text). Text written by Claude is eval material only (resources/ai/evals/README.md front matter: "eval material only, never a training target").

**Training is outside the repo (design intent).** Ruling D6 in docs/notes/decisions.md: training on the PC, in a container or a self-contained environment outside the repo; data generation runs at night, and training takes 1-2 h windows. The repo holds no training code.

**Repo consumers and tools.** Repo consumers: Ai_ParseTradeText / Ai_ValidateTradeReply (aivalidate_trade.cpp), AiGrammar_TradeText (aigrammar.cpp), and the schema-registry check AiSchema_CheckLine (aischema.cpp). Tools: llmrun check <schema-id> <file.jsonl> validates every JSONL line against a registered schema id (e.g. trade_reply); llmrun eval <model.rbm> runs the eval cases, default --cases resources/ai/evals/trader-v1.jsonl.

**Finished adapter enters as .rba.** A finished adapter enters the repo as an .rba: Rba_ConvertGgufLora (llm_adapter.h) or rbmconvert --lora in.gguf --base base.rbm out.rba (rbmconvert.cpp), then Llm_AdapterLoad.

**Eval set is measuring material only.** The eval set is measuring material only, never a training target - resources/ai/evals/README.md says so (AI integration plan 2.5).

**No trainer exists in the repo or the engine; LoRA is inference-only.** Llm_LoraAdd (src/engine/llm/llm_lora.cpp) adds y += scale*B(A x) per slot. Llm_AdapterLoad (src/engine/llm/llm_adapter.cpp) checks rba.kind, rba.version, base_hash (mismatch -> "adapter is for a different base model"), rank in 1..256, finite scale, tensor shapes against the base matrix, quant f32/f16/Q8_0, pair completeness, and that every tensor is consumed. Tensors are named blk.<layer>.<slot>.lora_a/.lora_b, slot in q k v o gate up down. Synth_Rba builds a synthetic adapter for tests. Rba_ConvertGgufLora maps GGUF attn_q/attn_k/attn_v/attn_output/ffn_gate/ffn_up/ffn_down to those slots; scale = alpha/rank, alpha from kv adapter.lora.alpha (default rank).

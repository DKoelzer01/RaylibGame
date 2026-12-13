---
id: infrastructure.subsystem-trader-training-pieces
title: "Where the trader adapter training pieces live: the repo consumers and what stays outside"
kind: subsystem
area: infrastructure
topics: [llm, adapters, trader, training, data-pipeline]
sources: ["src/engine/llm/llm_adapter.h", "tools/llm/rbmconvert.cpp", "tools/llm/llmrun.cpp", "resources/ai/evals/README.md", "docs/notes/decisions.md", "docs/project/design/model-runtime.md"]
paths: [src/engine/llm/llm_adapter.h, tools/llm/rbmconvert.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**The repo carries the consumers, not the training.** The trader adapter pipeline is split: data generation and training run outside the repo, and the repo holds the runtime, the validator and grammar twins, the converter and the eval tools.

**Data generation on deweyserver.** The datagen validator for trader replies lives on deweyserver (datagen/trader), outside the repo (docs/project/design/model-runtime.md names it; it is the third twin of the reply-text rules, see core.contract-trader-reply-text). Text written by Claude is eval material only (resources/ai/evals/README.md front matter: "eval material only, never a training target").

**Training is outside the repo (design intent).** Ruling D6 in docs/notes/decisions.md: training on the PC, in a container or a self-contained environment outside the repo; data generation runs at night, and training takes 1-2 h windows. The repo holds no training code.

**Repo consumers and tools.** Repo consumers: Ai_ParseTradeText / Ai_ValidateTradeReply (aivalidate_trade.cpp), AiGrammar_TradeText (aigrammar.cpp), and the schema-registry check AiSchema_CheckLine (aischema.cpp). Tools: llmrun check <schema-id> <file.jsonl> validates every JSONL line against a registered schema id (e.g. trade_reply); llmrun eval <model.rbm> runs the eval cases, default --cases resources/ai/evals/trader-v1.jsonl.

**Finished adapter enters as .rba.** A finished adapter enters the repo as an .rba: Rba_ConvertGgufLora (llm_adapter.h) or rbmconvert --lora in.gguf --base base.rbm out.rba (rbmconvert.cpp), then Llm_AdapterLoad.

**Eval set is measuring material only.** The eval set is measuring material only, never a training target - resources/ai/evals/README.md says so (AI integration plan 2.5).

---
id: infrastructure.subsystem-trader-training-pieces
title: "Where the trader adapter training pieces live: repo, deweyserver, the user's PC"
kind: subsystem
area: infrastructure
topics: [llm, adapters, trader, training, data-pipeline]
sources: ["src/engine/llm/llm_adapter.h", "tools/llm/rbmconvert.cpp", "tools/llm/llmrun.cpp", "resources/ai/evals/README.md", "#3211", "#3205", "#3087"]
paths: [src/engine/llm/llm_adapter.h, tools/llm/rbmconvert.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**No training code in the repo.** The repo holds no training code; the pipeline is split across three places, and the repo carries only the consumer twins.

**Data generation on deweyserver.** Data generation lives outside the repo, on deweyserver (~/deweyserver/datagen/trader, #3211); the dataset card and run reports go under notes/ai/datagen/ on the Z: share. The pipeline refuses author: claude text as a training target: Qwen4 writes training data, Claude writes only the eval sets (#3087 scope change).

**Training on the user's PC.** Training is deliberately outside the repo per ruling D6 (#3205): a container on the user's PC with PyTorch, PEFT or Unsloth and the llama.cpp tools pinned to the oracle commit; scripts under tools/ai/ run only inside that environment, never in the game build; outputs to Z:\claude-media\ai-training\<run id>.

**Repo consumers and tools.** Repo consumers: Ai_ParseTradeText / Ai_ValidateTradeReply (aivalidate_trade.cpp), AiGrammar_TradeText (aigrammar.cpp), and the schema-registry check AiSchema_CheckLine (aischema.cpp). Tools: llmrun check <schema-id> <file.jsonl> validates every JSONL line against a schema id from resources/ai/schemas/; llmrun eval <model.rbm> runs the eval cases, default --cases resources/ai/evals/trader-v1.jsonl.

**Finished adapter enters as .rba.** A finished adapter enters the repo as an .rba: Rba_ConvertGgufLora (llm_adapter.h) or rbmconvert --lora in.gguf --base base.rbm out.rba (rbmconvert.cpp), then Llm_AdapterLoad.

**Eval set is measuring material only.** The eval set is measuring material only, never a training target - resources/ai/evals/README.md says so (AI integration plan 2.5).

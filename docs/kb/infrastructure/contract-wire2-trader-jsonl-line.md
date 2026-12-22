---
id: infrastructure.contract-wire2-trader-jsonl-line
title: "wire2 trader JSONL line shape and its mapping to ChatML training turns"
kind: contract
area: infrastructure
topics: [llm, trader, training, data-pipeline]
sources: ["src/engine/llm/llm_traindata.cpp:TrainData_ParseLine", "src/engine/llm/llm_trainfit.cpp:LlmTrainFit", "src/engine/llm/llm_tokenizer.h:Tok_ChatML", "proposal #1664", "#3205"]
paths: [src/engine/llm/llm_traindata.cpp, src/engine/llm/llm_traindata.h, src/engine/llm/llm_trainfit.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e kb-card-lw23
status: draft
---
The wire2 trader training lines (deweyserver /home/claude/llm/datagen/trader/full-20261209-wire2) are JSONL with no "messages" key; the loader reads no such key. TrainData_ParseLine (src/engine/llm/llm_traindata.cpp) requires system (string, persona prompt), history (array of {d: user turn, reply: assistant reply}), d (string, current user turn, "round: r/3\ndeal: ..."), target (string, assistant reply in the wire2 three-line order: act and mood, speech, deal or "-"). Optional: id and split, strings carried on LlmTrainExample. episode, turn, parsed and meta are ignored by the loader.

Mapping (TrainData_ParseLine): system -> system turn, mask 0; each history entry d -> user turn, mask 0 and reply -> assistant turn, mask opt.trainOnHistory (LlmTrainDataOptions, default 0); d -> user turn, mask 0; target -> assistant turn, mask 1, the only trained turn by default. Each turn is tokenised alone with Tok_ChatML(addGenerationPrompt=false) (src/engine/llm/llm_tokenizer.h) and the segments concatenated; ids and mask are parallel vectors.

LlmTrainDataLoad failure handling: a parse failure or a missing or wrong-typed required key makes the line Malformed and bumps the skipped count; a tokenizer failure is Fatal and aborts the load.

Batching (LlmTrainFit, src/engine/llm/llm_trainfit.cpp): batch size 1, one Llm_TrainStep per example, Fisher-Yates shuffle of indices per epoch from an LCG seeded with opt.seed, no gradient accumulation. The split field is parsed but unused: no val-eval pass exists.

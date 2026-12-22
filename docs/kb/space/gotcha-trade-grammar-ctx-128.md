---
id: space.gotcha-trade-grammar-ctx-128
title: "The real trade grammar cannot finish on the unpatched ctx-128 base"
kind: gotcha
area: space
topics: [llm, trader, testing]
sources: ["src/space/llm.cpp:LlmEngineRun", "src/engine/llm/llm_synth.cpp"]
paths: [src/space/llm.cpp, src/engine/llm/llm_synth.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-review
status: draft
---
`AiGrammar_TradeText` cannot finish on the unpatched ctx-128 synthetic base even with a one-word persona: `LlmEngineRun`
needs prompt + maxNew <= ctx, and at maxTokens 94 the run ends "generation did not finish". Unit tests that need a finished
reply use `WriteSyntheticWeights` (context_length patched to 512); `EngineTradeRun` uses the literal grammar
`root ::= "ok"` on the small base. Prompt size side: `space.gotcha-trader-prompt-over-ctx-128`.

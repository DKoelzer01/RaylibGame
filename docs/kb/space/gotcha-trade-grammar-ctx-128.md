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
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
On the unpatched ctx-128 synthetic base the real trade grammar (`AiGrammar_TradeText`) does not finish, even with a
one-letter persona: `LlmEngineRun` rejects prompt + maxNew > ctx, and at maxTokens 94 the run ends "generation did not finish"
(test `EngineRunUsesTradeGrammarWithAdapter`). A test that needs a finished trade-grammar reply uses `WriteSyntheticWeights`
(context_length patched to 512); `EngineTradeRun` uses the literal grammar `root ::= "ok"` instead. Prompt size side:
`space.gotcha-trader-prompt-over-ctx-128`.

---
id: infrastructure.gotcha-eval-prompt-guards
title: "llmrun eval prompts with the bare player line only; its guards differ from the engine path's"
kind: gotcha
area: infrastructure
topics: [llm, eval, tooling]
sources: ["src/engine/llm/aievalgen.cpp:AiEval_GenOne", "src/space/llm.cpp:LlmEngineRun", "tools/llm/llmrun.cpp:Eval", "#3104", "#3893"]
paths: [src/engine/llm/aievalgen.cpp, src/space/llm.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-16 f906ac75 lw23-kb-card-1131
status: draft
supersedes: []
---
llmrun eval (Eval, tools/llm/llmrun.cpp) generates each case with AiEval_GenOne (src/engine/llm/aievalgen.cpp), which encodes only AiEvalCase.player: no system text, no persona, no serving-prompt blocks. The case ctx (AiJson) feeds only AiGrammar_Compile, never the prompt, so eval scores measure a bare player line, not the serving prompt (LlmEngineRun, src/space/llm.cpp, encodes persona plus messages with Tok_ChatML). Guards in AiEval_GenOne: the prompt must encode to 1..min(model.ctx, 4096) ids or the case fails with "prompt too long"; a tokenizer trie wider than the model vocabulary also reports "prompt too long". Generation stops at kv.len >= min(model.ctx, 4096) and still returns success, so a truncated reply scores as generated. The engine path rejects the same cap up front ("prompt too long: N tokens > cap"); the eval path does not.

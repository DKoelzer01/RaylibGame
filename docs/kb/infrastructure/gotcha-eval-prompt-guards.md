---
id: infrastructure.gotcha-eval-prompt-guards
title: "llmrun eval builds per-schema prompts in AiEval_PromptIds; plan-hints and other non-trader schemas get only the player line (plan-hints wrapped in ChatML, others bare-encoded)"
kind: gotcha
area: infrastructure
topics: [llm, eval, tooling]
sources: ["src/engine/llm/aievalgen.cpp:AiEval_GenOne", "src/engine/llm/aievalgen.cpp:AiEval_PromptIds", "src/engine/llm/aieval.cpp:AiEval_ScorePlanCase", "src/space/planhints.cpp:Plan_BuildRequest", "src/space/llm.cpp:LlmEngineRun", "tools/llm/llmrun.cpp:Eval", "#3104", "#3893", "kb proposal 2201"]
paths: [src/engine/llm/aievalgen.cpp, src/engine/llm/aieval.cpp, src/space/planhints.cpp, src/space/llm.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-28 701cb44bc coordinator-24
status: draft
supersedes: []
---
llmrun eval (Eval, tools/llm/llmrun.cpp) generates each case with AiEval_GenOne (src/engine/llm/aievalgen.cpp), which builds the prompt ids in AiEval_PromptIds per schema: layout_hints_building gets only a single user message with AiEvalCase.player (the bare player line, ChatML-encoded); trader_talk goes through Trader_TalkPromptIds, with ctx think/example overrides; trade_reply or an empty schema gets a system message from Trader_BuildSystem plus a user message from Trader_BuildTurn, both built from the case ctx, so ctx does reach the prompt for trade cases; any other schema falls back to a bare Tok_Encode of the player line. Eval prompts still differ from the serving prompt (LlmEngineRun, src/space/llm.cpp, encodes persona plus messages with Tok_ChatML). Guards in AiEval_GenOne: the prompt must encode to 1..min(model.ctx, 4096) ids or the case fails with "prompt too long"; a tokenizer trie wider than the model vocabulary also reports "prompt too long". Generation stops at kv.len >= min(model.ctx, 4096) and still returns success, so a truncated reply scores as generated. The engine path rejects the same cap up front ("prompt too long: N tokens > cap"); the eval path does not. Eval also skips the plan-hints game path: it never calls `Plan_BuildRequest` or `Plan_RequestHints` (src/space/planhints.cpp) and sets no request deadline, and plan cases are scored only on parse, in-vocab purpose and clamp no-op (`AiEval_ScorePlanCase`), not on size/storeys/budget against the request sentence.

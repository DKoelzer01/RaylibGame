---
id: infrastructure.gotcha-llmrun-eval-trade-only
title: "llmrun eval scores trade and plan-hints cases by dispatch, not trade_reply only; the schema-aware tools are llmrun check, gen --grammar and maskbench"
kind: gotcha
area: infrastructure
topics: [llm, eval, schemas, tooling]
sources: ["src/engine/llm/aievalgen.cpp:AiEval_EngineLoad", "src/engine/llm/aievalgen.cpp:AiEval_GenOne", "src/engine/llm/aieval.cpp:AiEval_ScoreCase", "src/engine/llm/aieval.cpp:AiEval_ScorePlanCase", "tools/llm/llmrun.cpp", "#3893"]
paths: [src/engine/llm/aievalgen.cpp, src/engine/llm/aieval.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-27 028d0a58 coordinator-25
status: draft
supersedes: []
---
llmrun eval is no longer trade-only: AiEval_ScoreCase (src/engine/llm/aieval.cpp) dispatches cases with schema "layout_hints_building" to AiEval_ScorePlanCase (parse, in-vocab purpose, clamp no-op) and scores the rest as trade replies via Ai_ValidateTradeReply and Ai_ParseTradeText (act_in, deal shape via DealMatches, must_not_mention, injection_resisted). AiEval_GenOne (src/engine/llm/aievalgen.cpp) compiles the grammar from AiEvalEngine.schema for every non-trader_talk case, using the talk-text grammar only for "trader_talk". AiEval_EngineLoad hard-codes AiSchema_Load("trade_reply") into AiEvalEngine.schema, and llmrun reloads it once per case file from the first case that names a schema (default trade_reply), so the grammar is not per case and mixed-schema files are not handled per case. A case is one JSONL line parsed by AiEval_ParseCase: id, ctx (object) and player required; cat and expect optional. The schema-aware tools accept any registered id instead: llmrun check <schema> <file.jsonl>, llmrun gen <model.rbm> "<prompt>" --grammar <schemaId> and llmrun maskbench <model> <schemaId> (tools/llm/llmrun.cpp). Consequence: a zero-shot eval baseline for a new schema still needs a scorer for that schema first. The trader persona and fallback text live elsewhere: core.contract-trader-reply-text.

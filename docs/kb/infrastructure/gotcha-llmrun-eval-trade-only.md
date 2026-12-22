---
id: infrastructure.gotcha-llmrun-eval-trade-only
title: "llmrun eval scores only the trade_reply schema; the schema-aware tools are llmrun check, gen --grammar and maskbench"
kind: gotcha
area: infrastructure
topics: [llm, eval, schemas, tooling]
sources: ["src/engine/llm/aievalgen.cpp", "src/engine/llm/aieval.cpp", "tools/llm/llmrun.cpp"]
paths: [src/engine/llm/aievalgen.cpp, src/engine/llm/aieval.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-13 kb-llm-infra-cards-3893g
status: draft
supersedes: []
---
llmrun eval scores every reply against the trade_reply schema only: AiEval_EngineLoad (src/engine/llm/aievalgen.cpp) hard-codes AiSchema_Load("trade_reply") into AiEvalEngine.schema, and AiEval_ScoreCase (src/engine/llm/aieval.cpp) calls Ai_ValidateTradeReply and Ai_ParseTradeText directly and scores the trade-only expect fields (act_in, deal shape via DealMatches, must_not_mention, injection_resisted). A case is one JSONL line parsed by AiEval_ParseCase: id, ctx (object) and player required; cat and expect optional. The schema-aware tools accept any registered id instead: llmrun check <schema> <file.jsonl>, llmrun gen <model.rbm> "<prompt>" --grammar <schemaId> and llmrun maskbench <model> <schemaId> (tools/llm/llmrun.cpp). Consequence: a zero-shot eval baseline for a new schema needs AiEvalEngine parameterised by schema id plus a scorer for that schema first. The trader persona and fallback text live elsewhere: core.contract-trader-reply-text.

---
id: infrastructure.gotcha-eval-schema-swap-needs-no-trie-rebuild
title: "Swapping AiEvalEngine.schema after EngineLoad needs no trie rebuild: the sampling trie is tokenizer-only"
kind: gotcha
area: infrastructure
topics: [llm, eval, schemas]
sources: ["src/engine/llm/aievalgen.cpp", "src/engine/llm/llm_gmask.cpp", "tools/llm/llmrun.cpp"]
paths: [src/engine/llm/aievalgen.cpp, src/engine/llm/llm_gmask.cpp, tools/llm/llmrun.cpp]
confidence: code-verified
verified: 2026-12-15 81c9f940 kb-infra-cards-3893zy
status: draft
supersedes: []
---

AiEval_EngineLoad (src/engine/llm/aievalgen.cpp) builds the engine's sampling trie with GMask_BuildTrie(out->tok, &out->trie), which reads only the tokenizer: the raw bytes of tokens of type 1 or 6 with non-empty raw (src/engine/llm/llm_gmask.cpp); the same load hard-codes AiSchema_Load("trade_reply", &out->schema). Grammar constraints are applied per case: AiEval_GenOne calls AiGrammar_Compile(e.schema, c.ctx, ...) for each case. llmrun eval (tools/llm/llmrun.cpp) replaces eng.schema after EngineLoad with AiSchema_Load(schemaId, &eng.schema, ...) when the first case in the file that names a schema (cases with an empty schema are skipped) names one other than trade_reply. So a caller can load a different registered schema id into eng.schema and generate cases under that grammar without rebuilding the trie. Scoring stays trade-only: this refines infrastructure.gotcha-llmrun-eval-trade-only, it does not correct it.

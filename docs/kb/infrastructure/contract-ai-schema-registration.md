---
id: infrastructure.contract-ai-schema-registration
title: "Registering a new schema id touches six places; the build needs no edit"
kind: contract
area: infrastructure
topics: [llm, schemas, grammar, tooling]
sources: ["src/engine/llm/aischema.cpp", "src/engine/llm/aigrammar.cpp", "src/engine/llm/aieval.cpp", "CMakeLists.txt"]
paths: [src/engine/llm/aischema.cpp, src/engine/llm/aigrammar.cpp, src/engine/llm/aieval.cpp, CMakeLists.txt]
confidence: code-verified
verified: 2026-12-13 kb-llm-infra-cards-3893g
status: draft
supersedes: []
---
Registering a new schema id X (precedent: goal_lines, the second schema) touches six places. (1) resources/ai/schemas/X.txt: five key: value lines, id, grammar, validator, fallback and eval_set, each required exactly once, fallback's value is JSON text on one line; AiSchema_Parse (src/engine/llm/aischema.cpp) rejects unknown and duplicate keys; the id must match [a-z0-9_]+ and AiSchema_Load (cwd-relative path resources/ai/schemas/<id>.txt) rejects a file whose id differs from the argument. (2) A grammar builder plus a branch in AiGrammar_Text (src/engine/llm/aigrammar.cpp) keyed on the grammar id; AiGrammar_Compile compiles it. (3) A validator function plus a branch in AiSchema_Validate keyed on the validator id; unknown id: false with reason "unknown validator <id>". (4) AiSchema_CheckLine runs the grammar-match step only when the grammar id is trade_reply_v1; extend that condition if llmrun check must grammar-check X. (5) The eval side is trade-only: AiEval_EngineLoad hard-codes trade_reply and AiEval_ScoreCase scores with the trade parser (infrastructure.gotcha-llmrun-eval-trade-only). (6) Tests: the rig helpers in the aigrammar.cpp unit-test block (struct Rig and Make(schemaId, ctxText, Rig*)) and the unit test AiSchema.LoadKnownIds in aischema.cpp, which lists the known ids and asserts each grammar id is the schema id plus "_v1". No build-file edit: CMakeLists.txt collects engine sources with file(GLOB_RECURSE ENGINE_SOURCES ... src/engine/*.cpp), so a new .cpp under src/engine/llm is picked up automatically.

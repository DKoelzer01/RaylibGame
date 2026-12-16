---
id: core.contract-aischema-eval-set-required
title: The schema eval_set key is required to parse but its value is stored as an unchecked string
kind: contract
area: core
topics: [llm, schemas, ai]
sources: [src/engine/llm/aischema.cpp, src/engine/llm/aischema.h, "#4124"]
paths: [src/engine/llm/aischema.cpp, src/engine/llm/aischema.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893zw
status: draft
---
AiSchema_Parse in src/engine/llm/aischema.cpp reads `key: value` lines and requires all five keys id, grammar, validator, fallback and eval_set: a missing one fails the parse with "missing eval_set" (or the matching key's name) and a repeated one fails it with "duplicate key". The eval_set value is stored as a std::string in AiSchema::evalSet (src/engine/llm/aischema.h). AiSchema_Load opens resources/ai/schemas/<id>.txt relative to the working directory, parses it with AiSchema_Parse and checks that the file's id equals the requested id; it does not check the eval_set value. Grep over src/ shows evalSet read nowhere but that assignment, and no code checks the value against the filesystem.

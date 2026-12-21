---
id: infrastructure.gotcha-aijson-no-serializer
title: AiJson parses JSON but has no serializer; tools hand-write output
kind: gotcha
area: infrastructure
topics: [llm, json, tools]
sources: ["src/engine/llm/aijson.h:AiJson_Parse", "src/engine/llm/aievalrun.cpp:AiEval_SummaryJson"]
paths: [src/engine/llm/aijson.h, src/engine/llm/aievalrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
src/engine/llm/aijson.h declares AiJson (Kind Null/Bool/Num/Str/Arr/Obj, Get, IsInt) plus AiJson_Parse(text, out, err) only - there is no serializer or writer. Limits: 65536 bytes input, depth 16, duplicate keys rejected. Code that must emit JSON hand-writes it and needs its own escaping: the eval summary is AiEval_SummaryJson in aievalrun.cpp, one fixed snprintf format string.

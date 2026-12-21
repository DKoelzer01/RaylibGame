---
id: infrastructure.contract-aischema-trade-reply-id
title: The trader schema id passed to AiSchema_Load is "trade_reply"
kind: contract
area: infrastructure
topics: [llm, schema, trader]
sources: ["resources/ai/schemas/trade_reply.txt", "src/engine/llm/aischema.h:AiSchema_Load", "tools/llm/llmrun.cpp"]
paths: [resources/ai/schemas/trade_reply.txt, src/engine/llm/aischema.h, tools/llm/llmrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
resources/ai/schemas/trade_reply.txt declares the trader schema under id "trade_reply", and that id is what AiSchema_Load takes: tools/llm/llmrun.cpp --grammar passes "trade_reply". Ai_ValidateTradeReply (src/engine/llm/aischema.h) expects the reply as an AiJson of Kind Str holding the raw text; Ai_ParseTradeText parses the 3-line trader reply into {act, mood, deal, say}, Ai_RenderTradeText is its inverse. Reply-text format: core.contract-trader-reply-text.

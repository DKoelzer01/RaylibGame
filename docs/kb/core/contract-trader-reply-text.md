---
id: core.contract-trader-reply-text
title: The trader reply is 3 lines of text, checked in three places that must agree
kind: contract
area: core
topics: [llm, trader, grammar]
sources: ["src/engine/llm/aivalidate_trade.cpp:Ai_ValidateTradeReply", "src/engine/llm/aigrammar.cpp:AiGrammar_TradeText", "resources/ai/schemas/trade_reply.txt", "src/engine/llm/aivalidate_trade.cpp:Ai_ParseTradeText", "#3327"]
paths: [src/engine/llm/aivalidate_trade.cpp, src/engine/llm/aigrammar.cpp, src/engine/llm/aischema.cpp, resources/ai/schemas/trade_reply.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-13 kb-core-infra-prog-cards-3893f
status: draft
---
Since #3327 (user ruling 2026-12-09) the trader reply is not JSON: three text lines plus a final newline. Line 1 `<act> <mood>`; line 2 one to three clauses joined by `|` (each
2-70 chars, `^[A-Za-z'][A-Za-z ,.;!?'-]{1,69}$`); line 3 `-` or `<sell|buy> <item> <qty> <price>` (qty 1-999, price 1-99999). Acts offer, counter and accept need the
deal line; every other act needs `-`. The game also checks the context table: item and side present, qty <= stock, price within lo..hi.

Three twins change together: the datagen validator (on deweyserver), `Ai_ValidateTradeReply`/`Ai_ParseTradeText` (aivalidate_trade.cpp) and `AiGrammar_TradeText` (aigrammar.cpp).
Tests: `AiGrammarTrade.AgreesWithValidator`, `AiSchema.TraderEvalFallbacksPass`. In a check file the reply is a JSON string with \n escapes. AiJson numbers are doubles: cast to long long
before std::to_string when building grammar text, or you get "99.000000".

**Invariant — text payloads splice into JSONL byte-exact.** The charsets `Ai_ParseTradeText` accepts contain no backslash, no double quote and no non-ASCII; the only JSON escape a reply value can contain is \n (line separator), so text payloads splice into JSONL byte-exact with no escaping logic (#3327).

**Invariant — old-order text cannot pass `Ai_ParseTradeText`.** Old-order text (deal on line 2) can never pass: line 2 must be a say clause whose charset admits no digits, while every deal line carries qty/price digits; a parse failure of an old-format sample is therefore unambiguous evidence of old order — swap detection during dataset re-serialisation needs no other signal.

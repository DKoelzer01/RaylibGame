---
id: infrastructure.filemap-trader-dataset-wire-order
title: Trader training datasets on deweyserver: the wire order each folder holds
kind: filemap
area: infrastructure
topics: [llm, trader, training, data-pipeline]
sources: ["src/engine/llm/aigrammar.cpp:AiGrammar_TradeText", "src/engine/llm/aivalidate_trade.cpp:Ai_ParseTradeText"]
paths: [src/engine/llm/aigrammar.cpp, src/engine/llm/aivalidate_trade.cpp]
confidence: code-verified
verified: 2026-12-13 99e07106
status: draft
---
The trader reply is 3 lines: line 1 `<act> <mood>`; line 2 the speech, one to three clauses joined by `|`; line 3 a deal `<sell|buy> <item> <qty> <price>` or `-`. The grammar twin AiGrammar_TradeText (src/engine/llm/aigrammar.cpp) and the parser twin Ai_ParseTradeText (src/engine/llm/aivalidate_trade.cpp) both write and read this order; the format card is core.contract-trader-reply-text.

The training datasets live on deweyserver under /home/claude/llm/datagen/trader/: full-20261209 holds the OLD wire order, the deal line on line 2 before the speech; full-20261209-wire2 holds the NEW order, speech on line 2 and the deal last. full-20261209-wire2 matches the grammar and parser order above; full-20261209 does not.

---
id: ui-ux.gotcha-trader-ctx-sell-only
title: Trader_BuildCtxJson emits side sell for every entry, so a buy deal fails validation
kind: gotcha
area: ui-ux
topics: [trader, llm, testing]
sources: ["src/space/trader.cpp:Trader_BuildCtxJson", "src/space/trader.cpp:Trader_ApplyTrade", "src/engine/llm/aivalidate_trade.cpp:FindEntry", "src/engine/llm/aivalidate_trade.cpp:Ai_ValidateTradeReply", "resources/data/trader_stock.txt", "#3893"]
paths: [src/space/trader.cpp, src/engine/llm/aivalidate_trade.cpp, resources/data/trader_stock.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-15 976d6569 kb-uiux-cards-3893i
status: draft
---

Trader_BuildCtxJson (src/space/trader.cpp) writes one entry per stock item, each with "side":"sell". Trader_LoadStock reads `trader <name>` and `item <id> <price> <qty>` lines and rejects any other line with "unknown line". Ai_ValidateTradeReply looks the deal up with FindEntry (src/engine/llm/aivalidate_trade.cpp): a buy of a stocked item fails "side not offered", and an unknown item fails "item not in table". So a buy deal fails validation, and Trader_ValidateReply returns the fallback text with usedFallback set. Each production caller of Trader_ApplyTrade in trader.cpp passes text that Trader_ValidateReply accepted. The buy branch runs in the unit tests, which call Trader_ApplyTrade directly. Two details: a buy with playerItems null fails "player items unknown" and nothing moves, and an item not in stock fails "item not in stock" on either side. A test that expects a successful buy through Trader_ValidateReply must extend Trader_BuildCtxJson first.

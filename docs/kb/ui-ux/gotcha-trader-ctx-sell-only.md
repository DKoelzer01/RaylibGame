---
id: ui-ux.gotcha-trader-ctx-sell-only
title: The trader runtime ctx is sell-only, so a validated reply can never carry a buy deal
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

Trader_BuildCtxJson (src/space/trader.cpp) emits every stock entry with "side":"sell" and never a buy entry, and
trader_stock.txt has no wants syntax (an item line is `item <id> <price> <qty>`), so the runtime ctx is sell-only.
Ai_ValidateTradeReply looks the deal up with FindEntry (src/engine/llm/aivalidate_trade.cpp): a buy of a stocked item
fails "side not offered", an unknown item fails "item not in table". A validated reply can therefore never carry a buy
deal, and Trader_ApplyTrade's buy branch (player payout, stock return) is reachable only from direct calls and unit
tests, not from a validated reply. Two details of Trader_ApplyTrade: a buy with playerItems null is rejected
"player items unknown" and nothing moves, and a missing item gives "item not in stock" on both sides. A test expecting a
successful buy through Trader_ValidateReply must extend Trader_BuildCtxJson first.

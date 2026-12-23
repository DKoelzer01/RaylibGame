---
id: ui-ux.state-trader-context-gaps
title: "In-game trader: no copper owner, no player identity, no wants or news data"
kind: state
area: ui-ux
topics: [trader, llm, economy]
sources: ["src/space/traderpanel.cpp:Send", "src/space/trader.cpp:Trader_ApplyTrade", "src/space/trader.cpp:Trader_ValidateDeal", "src/space/trader.cpp:Trader_LoadStock", resources/data/trader_stock.txt, "#3104", "#3212", "#3079"]
paths: [src/space/traderpanel.cpp, src/space/trader.cpp, src/engine/llm/trader_prompt.cpp, resources/data/trader_stock.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 e6f03326 coordinator-6
status: draft
---
**No money or goods move for the player.** The panel (src/space/traderpanel.cpp) calls `Trader_TalkBegin` with null `playerCopper` and `playerItems`. `Trader_ApplyTrade` refuses both sides: a sell with "player copper unknown" (#5503), a buy with "player items unknown". `Trader_ValidateDeal` alone still skips the coin check on a null `playerCopper`; the host's `TradeRequest` case (src/space/hostserver.cpp) relies on that. There is no currency field on `PlayerSession`; adding one changes the save format.

**Prompt blocks with no data** (the context builder in src/space/trader.cpp): `them` is the fixed "a customer" (single-player ruling, #3104), and `wants` and `news` are left empty. `Trader_LoadStock` reads only `trader` and `item` lines, so a trader's wants need a new stock-file line kind first.

Related: ui-ux.gotcha-trader-ctx-sell-only.

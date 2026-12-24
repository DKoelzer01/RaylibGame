---
id: space.invariant-no-currency-item
title: "No currency item: money is a caller-held int64 of copper"
kind: invariant
area: space
topics: [trade, inventory]
sources: ["src/space/trader.h:Trader_ApplyTrade", "src/space/townmarket.h:TownMarket_SellItem", "src/space/barterui.cpp:BarterUI_Copper", "src/space/hostserver.cpp:barterCopper", "#3781"]
paths: [src/space/trader.h, src/space/townmarket.h, src/space/barterui.cpp, src/space/hostserver.cpp, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
items.txt has no coin item and no player wallet is saved. Trade APIs take copper from the caller (`int64_t*` / `int64_t&`).
The caravan ledgers are unsaved: `BarterUI`'s file-local one, and for a joined player the host's `Remote::barterCopper`
(src/space/hostserver.cpp), whose balance `MsgBarterResult` sends back (#3781). The host keeps no copper for a joined player's trader trade: it refuses
every `TradeRequest`, sell and buy, with "player copper unknown" when the deal otherwise passes (#5632). A saved wallet or a coin item is a new system.
`copper_ingot` appears in recipes.txt but not items.txt, so items.txt is not the full list of item ids.

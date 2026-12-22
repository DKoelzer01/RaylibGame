---
id: space.invariant-no-currency-item
title: "No currency item: money is a caller-held int64 of copper"
kind: invariant
area: space
topics: [trade, inventory]
sources: ["src/space/trader.h:Trader_ApplyTrade", "src/space/townmarket.h:TownMarket_SellItem", "src/space/barterui.cpp:BarterUI_Copper"]
paths: [src/space/trader.h, src/space/townmarket.h, src/space/barterui.cpp, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-review
status: draft
---
items.txt has no coin item and no player wallet is saved. Trade APIs take copper from the caller (`int64_t*` / `int64_t&`);
`BarterUI` keeps its own file-local, unsaved ledger. A wallet, coin item or balance replication is a new system.
`copper_ingot` appears in recipes.txt but not items.txt, so items.txt is not the full list of item ids.

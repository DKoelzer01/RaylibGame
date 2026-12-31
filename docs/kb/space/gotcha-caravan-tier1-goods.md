---
id: space.gotcha-caravan-tier1-goods
title: The caravan carries only tier 1 trade goods; read prices and stock from tradegoods.txt
kind: gotcha
area: space
topics: [trade]
sources: [src/space/caravan.cpp:LoadStock, src/space/tradegoods.cpp:TradeGoods_SellCopper, resources/data/tradegoods.txt, "#3781"]
paths: [src/space/caravan.cpp, src/space/tradegoods.cpp, resources/data/tradegoods.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-D
status: draft
---
**Trap.** `resources/data/tradegoods.txt` lists three tiers, but the caravan's `LoadStock` keeps only `tier == 1` goods.
`Caravan_Goods` and `Caravan_StockOf` (0 if not carried) show nothing else. A table that fails to load leaves the caravan
empty.

The player sells at `buyCopper / 2` (integer). Stock from sales is capped at 99999.

**What to do.** Tests and specs take prices and stock from the file as it is now, never from an older spec.

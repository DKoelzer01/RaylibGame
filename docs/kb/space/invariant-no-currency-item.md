---
id: space.invariant-no-currency-item
title: "No currency item: money is a caller-held int64 of copper"
kind: invariant
area: space
topics: [trade, inventory]
sources: ["src/space/trader.h:Trader_ApplyTrade", "src/space/townmarket.h:TownMarket_SellItem", "src/space/barterui.cpp:BarterUI_Apply", "src/space/hostserver.cpp:BarterRequest", "src/space/trader_purse.cpp:TradePurse_Save", "src/space/gamesave.cpp:copper", "#3781", "#5643"]
paths: [src/space/trader.h, src/space/townmarket.h, src/space/barterui.cpp, src/space/hostserver.cpp, src/space/trader_purse.cpp, src/space/gamesave.cpp, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-26 644bc429 kb-caravan-purse-stale-5643
status: draft
---
items.txt has no coin item. Money is a caller-held `int64_t` of copper: trade APIs take it by `int64_t*` / `int64_t&`, and the player's wallet is `survival.copper`, saved per player as a `copper` line (missing = 0).
The caravan's money is not a per-player ledger. It is the shared, saved `TradePurse` under `kCaravanPurseId` ("caravan"), capped at the `trader_purse.txt` size and refilled over 7 trade days. `BarterUI_Apply` (local, and the host's `BarterRequest` on `rm.survival.copper`) caps a sale at what `purse.left` pays for and moves `purse.left` with the deal; `MsgBarterResult` sends back the player's copper and `purse.left` (#3781, #5643). Purses save as `purse <id> <left> <day>` lines via `TradePurse_Save` / `TradePurse_LoadLine`.
The host also settles a joined player's `TradeRequest` against `rm.survival.copper` via `Trader_Settle`, answering with the trader's purse (#5643). A coin item is a new system; a saved wallet is not: `survival.copper` is saved.
`copper_ingot` appears in recipes.txt but not items.txt, so items.txt is not the full list of item ids.

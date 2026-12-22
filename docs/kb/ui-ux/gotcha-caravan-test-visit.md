---
id: ui-ux.gotcha-caravan-test-visit
title: "Scenarios: Caravan_ForceVisit starts no visit without a plot; set the visit and stand directly"
kind: gotcha
area: ui-ux
topics: [scenarios, testing, trader]
sources: [src/space/caravan.cpp:Caravan_Update, src/space/caravan.cpp:Caravan_Reset, tests/scenarios/civ_trader_barter.cpp, "#3781"]
paths: [src/space/caravan.cpp, src/space/caravan.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 kb-uiux-3893-b3
status: draft
---
**Symptom:** a scenario calls `Caravan_ForceVisit()` and `Caravan_VisitActive()` never turns true.

**Cause:** `ForceVisit` only marks the visit due. `Caravan_Update` starts it only with authority and when
`player.nearest` has a plot; a sandbox scenario player has none.

**Do:** `Caravan_Reset()` first (it clears the visit and reloads the stock), then `Caravan_SetVisitForTests(start, end,
id, next)`, and `Caravan_SetStandForTests(bodyId, local)` when the player must be near the stand. The other order wipes
the visit.

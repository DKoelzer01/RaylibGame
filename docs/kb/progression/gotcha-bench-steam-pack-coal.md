---
id: progression.gotcha-bench-steam-pack-coal
title: "The progression bench crafts steam packs twice; MineOre tops coal up to a level, so each target covers the spends before the next one"
kind: gotcha
area: progression
topics: [tests, progression-bench, coal, recipes]
sources: [src/space/progression_test.cpp:Build, src/space/progression_test.cpp:Craft, src/space/progression_test.cpp:MineOre, src/space/progression_test.cpp:Progression_Update, resources/data/recipes.txt]
paths: [src/space/progression_test.cpp, resources/data/recipes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
status: draft
---

**The trap.** The --test-progression bench (src/space/progression_test.cpp, Build()) calls `Craft("steam_pack", 20)` twice: once for the steam_power research step, once for the wire_drawing step. The recipe `steam_pack 1 = iron_plate 1, cogwheel 1, coal 1` (resources/data/recipes.txt) spends 20 coal per craft, 40 total; the cogwheel inputs (shaft, any_planks) spend none. The other coal spenders up to the coke step: 1 in the campfire firing the crucible, 30 under its 198 logs, 56 in the coke oven - 127 coal with the steam packs. Craft() sets failed on missing inputs and Progression_Update() fails the bench at once (else a step times out after 120 s). MineOre(kind, want) tops the inventory up to want (it is not an amount to mine) and keeps a per-kind cursor (oreNext). The four coal steps up to the coke step ask for 33, 22, 23 and 62 held, so each target must cover what is spent before the next coal step: 33 covers 1 + 30, 22 and 23 cover 20 each, 62 covers 56.

---
id: progression.gotcha-bench-steam-pack-coal
title: The progression bench crafts steam packs twice; its coal budget is 126 of the 140 mined
kind: gotcha
area: progression
topics: [tests, progression-bench, coal, recipes]
sources: [src/space/progression_test.cpp:Build, src/space/progression_test.cpp:Craft, src/space/progression_test.cpp:MineOre, src/space/progression_test.cpp:Progression_Update, resources/data/recipes.txt]
paths: [src/space/progression_test.cpp, resources/data/recipes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-16 b035575d lw23-kb-card-1422
status: draft
---

**The trap.** The --test-progression bench (src/space/progression_test.cpp, Build()) calls `Craft("steam_pack", 20)` twice: once for the steam_power research step, once for the wire_drawing step. The recipe `steam_pack 1 = iron_plate 1, cogwheel 1, coal 1` (resources/data/recipes.txt) spends 20 coal per craft, 40 total; the cogwheel inputs (shaft, any_planks) spend none. The ladder's other coal spenders: 30 coal under the campfire's 198 logs, 56 in the coke oven - 126 of the 140 coal the mining step gathers. Craft() sets failed on missing inputs and Progression_Update() fails the bench at once (else a step times out after 120 s). MineOre() keeps a per-kind cursor (oreNext), so several steps may each mine coal, but the totals must cover every consumer.

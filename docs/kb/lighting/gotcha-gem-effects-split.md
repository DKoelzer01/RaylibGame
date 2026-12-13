---
id: lighting.gotcha-gem-effects-split
title: Gem effects split between the engine build and the melee runtime; gems are data-driven since #2232
kind: gotcha
area: lighting
topics: [gems, composed, melee]
sources: ["resources/data/gems.txt", "src/engine/composed.cpp:Composed_SetGem", "src/space/melee.cpp:Weapon_GemEffect", "#2232", "#422"]
paths: [src/engine/composed.cpp, src/space/melee.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 kbcards-lighting-3c
status: draft
---
Since #2232 gems come from resources/data/gems.txt (8 gems: ruby, sapphire, emerald, amethyst, quartz, peridot, obsidian, diamond); diamond is a gem with mine tier +1. Two effect paths: Composed_SetGem (src/engine/composed.cpp) applies durability, damage and mine-tier multipliers at build time, up to the socket count; Weapon_GemEffect and GemStatusOf (src/space/melee.cpp) map the first status gem (burn, chill, shock, bleed, poison) to a StatusKind and scale poise at runtime. The 8-gem list is still hard-coded in about 6 test and tool files (melee.cpp, main.cpp, itemicons.cpp, orefamilies.cpp, progression_test.cpp, composed.cpp); a new gem needs the data file and those lists.

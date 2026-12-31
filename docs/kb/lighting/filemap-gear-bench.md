---
id: lighting.filemap-gear-bench
title: gear_bench.txt row grammar, part_materials.txt sockets, Gear_RarityName
kind: filemap
area: lighting
topics: [gear, data, bench]
sources: [src/engine/gearbench.cpp:GearBench_LoadText, src/engine/gear.cpp:Gear_RarityName, src/engine/composed.cpp:Composed_Stats, resources/data/gear_bench.txt, resources/data/part_materials.txt, "#3353", "#3354"]
paths: [resources/data/gear_bench.txt, resources/data/part_materials.txt, src/engine/gearbench.cpp, src/engine/gear.cpp, src/engine/composed.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e4322e9f kb-review
status: draft
---
**gear_bench.txt** is parsed by `GearBench_LoadText`: an unknown row type or bad field returns false and the tables are published only at the end, so a rejected text changes nothing. Rows (all GUESS values): `salvage | rarity 1..5 | y0 | y7` (every rarity needs one), `affix | c0 | c7`, `reroll | rarity 1..5 | cost>=1`, `raise | target rarity 2..5 | cost` (target 5 is priced in `ancient_essence`, not shards), `socket | rarity 0..5 | cost` (#3354), `transfer | rarity 1..5 | cost`. A new row type needs its own branch before the final `else return false`, a local array and a copy into the globals. Cost getters return 0 for a rarity with no row, which callers read as "not offered".

**Rarity scale:** `Gear_RarityName` returns `const char*` (Common, Uncommon, Rare, Epic, Mythic, Ancient, clamped 0..5), so write `std::string(Gear_RarityName(r))` to concatenate. Raise costs are for the TARGET rarity (rarity+1), reroll costs for the copy's own; "Ancient needs Ancient essence" is the refusal for a Mythic copy of tier 6+ without enough essence.

**part_materials.txt** rows are `id | Name | r,g,b | toolTier | hardness | toughness | density | sockets | durabilityFactor` with no "material |" prefix (gear_tiers.txt has one). `sockets` is field 8; `Composed_Stats` takes the max of head and binding sockets. Bronze 1, iron 0, steel 2 on 2026-12-10: a test adding a socket to a Common copy needs an iron head or the copy is already at its cap. code_grep with `\|` inside an alternation returns nothing on these files; search a single word.

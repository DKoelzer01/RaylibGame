---
id: lighting.filemap-gear-affixes
title: affixes.txt rows, GearTune rarity constants and the gear tests
kind: filemap
area: lighting
topics: [gear, loot, affixes, data]
sources: [src/engine/gear.cpp:Gear_LoadText, src/engine/gear.h, resources/data/affixes.txt, "#3351"]
paths: [src/engine/gear.cpp, src/engine/gear.h, resources/data/affixes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
`Gear_Load` (src/engine/gear.cpp) reads resources/data/affixes.txt and gear_tiers.txt by default.

**affixes.txt row:** `id | kinds | group | minr | weight | live | scale | t0 lo-hi | t7 lo-hi | text`. `kinds`: comma list of the classes `Gear_KindsOf` returns (weapon, ranged, armour and its slot, tool, and `focus` for wand, staff and scepter, #3675). `group` `-` = no exclusive group (a roll drops the other rows of a picked group). Ranges are raw units at item tier 0 and tier 7, interpolated by tier. `{v}` in `text` is the value. `live=0` rows are never rolled or applied; the file header lists which ids are consumed and by which hook, so a new live id also needs code. Keep durability rows last: file order breaks roll ties.

**Rarity constants** (`GearTune`, src/engine/gear.h): kRarities, kCount (affixes per rarity), kFloor/kCap (roll floor and cap within the tier range), kColour, kSlotShare (armour slot scaling), kMaxOver (clamp on a read value).

**Item record:** `r=<0..5>`, `a=<id>:<milli>,...`, `u=<id>` (gear.h; lighting.item-data).

**Tests:** `TEST(Gear, ...)` in gear.cpp; `TEST(GearLoot, ...)` in gearloot.cpp; scenarios tests/scenarios/gear_*.cpp.

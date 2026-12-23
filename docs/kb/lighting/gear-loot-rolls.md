---
id: lighting.gear-loot-rolls
title: "Gear loot rolls: sources, seeds, the two hooks, and the add-after-deltas trap"
kind: subsystem
area: lighting
topics: [loot, gear, multiplayer]
sources: [src/engine/gearloot.cpp:GearLoot_Roll, src/space/ruincache.cpp, src/space/hostserver.cpp, "#3352", "#3421"]
paths: [src/engine/gearloot.cpp, src/engine/gear.cpp, resources/data/uniques.txt, resources/data/loot_rarity.txt, src/space/ruincache.cpp, src/space/animals.cpp, src/space/hostserver.cpp, src/engine/inventory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`resources/data/loot_rarity.txt` (all numbers GUESS): `source` rows (chance %, rarity weights c u r e m a, floor, endgame), `creature` rows (species -> source + ladder tier), `pool` rows (class + head/handle/binding per tier; `GearLoot_Pool` takes the highest line <= tier), `odds`. `GearLoot_Roll` draws chance, pool entry, rarity (`GearLoot_PickRarity`), then `Gear_Roll`, from `GearSplitMix` seeded by `GearLoot_Seed` = FNV-1a-64 of "<worldSeed>|<source key>|<player id>". Odds: Rare+ weights x min(cap, 1 + per_level x combat level), x hard on Hard; Ancient only where endgame 1.

**Uniques (#3357).** After the rarity pick, a source with `unique <pct>` > 0 may pin a unique: one is drawn uniformly, with the same `GearSplitMix`, from all uniques.txt rows whose kinds meet `Gear_KindsOf(cls)` (each once). It sets `u=`, keeps `r=` when rarity > 0 and skips `Gear_Roll`. With pct 0 no extra draw happens, so other sources' rolls are unchanged. The item tooltip's rarity header (gameui.cpp) shows only when `Gear_RarityOf(data)` > 0, so keep `r=` on any record path. Tests that swap the tables use `LootTablesGuard`.

**Hooks.** `Cache_Open` (ruincache.cpp) fills a `CacheGear` (player id + combat level in, `InvSlot` copies out). `Kill` (animals.cpp) rolls once per kill: single player adds to the bag, a server kill returns the copies through `Animals_HitNetEvent`'s gear list to `CreditKill`, a creature-on-creature kill drops a pile (who gets it: `lighting.contract-loot-ownership`). A cache opens once per world, so the opener gets the roll; per-player chest state and contributor drops are #3421.

**Trap: add the instance AFTER the inventory deltas.** On the host a remote player's `Inventory` has journal = true: `addInstance` logs the item with its record and the client gets it via `FlushInstanceDeltas`. `SendChangedItems` / `SendInventoryDeltas` send amounts by item id and `Inventory::amount` counts instances too, so adding an instance BEFORE building the deltas shows the item twice on the client. Call `addInstance` after `SendChangedItems` (hostserver `OnCacheAction`) or CreditKill's deltas.

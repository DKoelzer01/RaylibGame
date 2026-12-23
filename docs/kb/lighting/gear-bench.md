---
id: lighting.gear-bench
title: "Gear bench at the anvil: salvage, affix, reforge, socket, transfer"
kind: subsystem
area: lighting
topics: [gear, bench, multiplayer, items]
sources: [src/engine/gearbench.cpp:GearBench_Salvage, src/engine/gearbench.cpp:GearBench_Reroll, src/engine/gearbench.cpp:GearBench_Socket, src/space/gearbenchplay.cpp:GearBenchPlay_Apply, "#3353", "#3354", "#3476"]
paths: [src/engine/gearbench.cpp, src/space/gearbenchplay.cpp, resources/data/gear_bench.txt, src/engine/netproto.cpp, src/engine/composed.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
**Station.** The bench is the Anvil part: an action needs an anvil within `kGearBenchRange` (4 m) of the player's feet (`GearBenchPlay_AnvilDistanceAt`); there is no separate bench part. Tables: `resources/data/gear_bench.txt` (row grammar: `lighting.filemap-gear-bench`), all numbers GUESS.

**One path.** `GearBenchPlay_Apply(inv, op, item, data, affix, anvilDist, seed)`: offline/host UI calls it on the local inventory (`GearBenchPlay_Do`); a joined client sends `NetMsg::GearBench` (`gGearBenchRequest`) and the host handler in hostserver.cpp applies it to the remote inventory, then `SendChangedItems`. UI: `GearBenchPlay_DrawUI` from `gameui.cpp:DrawCrafting`. The op numbers and the places a new op needs: `ui-ux.gotcha-gearbench-op-places`. Ops 1-6 are valid (1 salvage, 2 affix, 3 reroll, 4 raise, 5 transfer carrying item2+data2, 6 socket); op 7 is the first unknown op (tests use it as the unknown action).

**Ops.** Salvage: `GearBench_Salvage` destroys a copy above Common for N shards of its rarity (`shard_uncommon..shard_ancient` in items.txt), N = lround(lerp(y0, y7, tier/7)) by `Gear_TierOf`; Common is refused. Add affix: `GearBench_AddAffix` works on a PLAIN copy only (`GearBench_IsPlain`: gear class, no r, no a=), the affix must be in `GearBench_Eligible`, costs Uncommon shards, sets r=1 and one `a=<id>:<milli>`. Reroll (`GearBench_Reroll`): `Gear_Roll` at the same rarity from `GearSplitMix(seed)`, shards of the copy's own rarity. Raise (`GearBench_Raise`): rarity+1, affix ids kept with values re-rolled at the new floor/cap, plus one new affix when `GearTune::kCount` grows. Targets 2..4 pay shards of the TARGET rarity. Target 5 (Mythic -> Ancient, #3329) needs `Gear_TierOf` >= 6 ("Ancient reforge needs a tier 6 or higher item") and pays `ancient_essence` priced by the `raise | 5` row ("Ancient needs Ancient essence" when short or unpriced). Socket (`GearBench_Socket`, #3354): the key `k=N` counts bench sockets; `Composed_Stats` sockets = max(material sockets, k), so they never stack; caps by rarity 0..5 = 1,1,1,2,3,3 (`GearBench_SocketCap`), cost shard of max(rarity,1).

**Validation (#3476).** `GearBenchPlay_Apply` checks op, item (gear class, <= 64 chars), data (`ItemData::Valid`, <= 255) and, for the affix op, the affix id ([a-z0-9_], <= 24) BEFORE the range check; a bad request leaves the bag unchanged. Salvage dry-runs on a copy of the inventory and refuses "no room for the shards" so the item and the shards are never both lost. `GearBench_LoadText` rejects negative yields and costs below 1; `Gear_AffixesOf` parses with strtoll and clamps to INT_MAX (long is 32-bit on Windows).

**Traps.** A delegate envelope that says "op N is unlanded" must be checked against staging; a filtered test_cmd hides regressions in neighbouring ops. Tests: `GearBench.*`, `GearBenchPlay.*`, scenarios `gear/bench-affix`, `gear/reforge-ui` (visual); the host handler has no joined-client scenario.

---
id: terrain.contract-rivers-lakes
title: Lake queries, the river cache key and the per-build stored network
kind: contract
area: terrain
topics: [rivers, lakes, cache]
sources: [src/engine/rivers.cpp:fineLakeAt, src/engine/voxel.cpp:RiverCacheKey, "#2526"]
paths: [src/engine/rivers.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-terrain-cards-3893zzk
status: draft
---
`RiverNetwork::lakeAt(dir, level, outside, id)` (rivers.cpp) delegates to `fineLakeAt`: `outside = 0.0f` with a valid
id ONLY when the queried cell is itself a lake cell; a non-lake cell within `2 * kLakeMargin` of a lake gets
`outside` greater than 0 (direction distance to the lake's flow direction, minus half a cell). So `outside == 0.0f`
asks "is this a lake cell"; `lakeInfo(id).level` gives the level.

Enumerating lakes: `lakes` is a private member of `RiverNetwork` and `lakeInfo(id)` is public, so there is no public lake enumeration. Callers sample `lakeAt(dir, level, outside, id)` over directions, dedupe by the returned id, and read `lakeInfo(id).level` and `.cells`.

Cache keys: `RiverCacheKey` (voxel.cpp) mixes the RAW `RAYLIBGAME_LAKE_SPILL` string ("-" when unset) into the network
cache key, so an explicit `=1` run and an unset run get different keys for the same effective rule. Stored `.rivers`
files are keyed through `kRiverBuildStamp` (`__DATE__ " " __TIME__`) folded by `StampedKey` at save and load: any
rivers.cpp recompile rejects the previously stored network.

Shore heuristic: the elevation lake branch (voxel.cpp) fills low banks assuming the OLD level rule (level = highest
filled height); under the spill rule the same fill also lifts rim cells at the spill point. Lakes have no
inside-basin bowl rule (ponds do: `kStillFreeboard`).

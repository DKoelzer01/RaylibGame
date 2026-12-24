---
id: terrain.contract-rivers-lakes
title: Lake queries, the river cache key and the per-build stored network
kind: contract
area: terrain
topics: [rivers, lakes, cache]
sources: [src/engine/rivers.cpp:lakeAt, src/engine/voxel.cpp:RiverCacheKey, "#2526", "#2523", src/engine/rivers.h:RiverNetwork::Fall]
paths: [src/engine/rivers.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 90474789 lw23-kb-rivers-lakes-fix
status: draft
---
`RiverNetwork::lakeAt(dir, level, outside, id)` (rivers.cpp) has two implementations: a bake-native network delegates to `fineLakeAt`; a network built from a height function answers from its lake-cell grid. A lake cell gets `outside = 0.0f` and a valid id. A non-lake cell near a lake, under `2 * kLakeMargin` (120 m), gets `outside` as its distance to the nearest lake cell's centre; on a bake-native network that distance is less half a cell and clamped at 0, so `outside == 0.0f` there does not prove a lake cell. `lakeInfo(id).level` gives the level.

Cache keys: `RiverCacheKey` (voxel.cpp) mixes the RAW `RAYLIBGAME_LAKE_SPILL` string ("-" when unset) into the network cache key, so two runs of the same effective rule with different text - `=0` versus unset, `LakeSpillRule` reading unset or a leading `0` as off - get different keys. Stored `.rivers` files are keyed through `kRiverBuildStamp` (`__DATE__ " " __TIME__`) folded by `StampedKey` at save and load: any rivers.cpp recompile rejects the previously stored network.

Shore heuristic: the elevation lake branch (voxel.cpp) fills low banks assuming the OLD level rule (level = highest filled height); under the spill rule the same fill also lifts rim cells at the spill point. Lakes have no inside-basin bowl rule (ponds do: `kStillFreeboard`).

Falls (`RiverNetwork::Fall`, from `waterfalls()` / `forEachFallNear`): `lip` is a unit direction, not a position (the
world lip is `lip * (planet radius + top)`); `down` is the downstream direction. Use `poolRadius`/`poolDepth`;
`FallSite` is private.

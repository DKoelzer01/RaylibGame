---
id: terrain.contract-saves
title: Terrain and saves
kind: contract
area: terrain
areas: [terrain, saves]
topics: [contract, saves, cache]
sources: [src/engine/world.cpp:SaveRegionsFor, src/engine/world.cpp:LoadRegionsFor, src/engine/terraindeltas.h, src/engine/world.cpp:ErosionCachePath, src/engine/world.cpp:SharedBake_Before, src/engine/worldgenparams.cpp, "#1693", "#2371", src/engine/inflate_safe.h:InflateChecked, "#3550"]
paths: [src/engine/world.cpp, src/engine/terraindeltas.h, src/engine/erosion.cpp, src/engine/worldgenparams.cpp, src/engine/inflate_safe.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**What a save holds of the terrain**: only the edits, as region files (magic `RGN5`: the 0.25 m delta lattice, 32^3
chunks, 16 chunks per region axis). `ReadRegion` (called by `LoadRegionsFor`) skips any other magic with a log line ("terrain edits on the old
1 m lattice, skipped"). Everything else is regenerated from the seed and the world's settings.

**Files beside a save** (caches, safe to delete; they are rebuilt):
- `<save>.erosion`: the bake (`terrain.bake-cache`); a copy is shared through `saves/bakes` for new saves of the same
  world (#2371);
- `<save>.erosion.rivers`: the stored river network;
- `<save>.worldgen` (`worldgenparams.cpp`): the world's generation settings (`WorldGenParams`, text). This one is **not** a cache: the
  same seed with other settings is another world. Its key is part of the bake key
  (unit test `WorldGenParams.EveryFieldRoundTripsThroughTheText`).

**Terrain promises**: the same seed, settings and code version regenerate the same ground under the saved edits.

**What breaks saves**:
- changing the generated ground (bake version, noise, caves, rivers): old edits stay where they were while the
  ground moves, so tunnels and bases can end up in rock or air. Allowed (the project accepts save-breaking changes)
  but it must be noted in the PR;
- changing the delta lattice or the region format: needs a new magic; versioned migration is planned (#1693);
- renumbering `VoxelMaterial`: placed materials are stored by id.

Structures underground are box carves stored as ordinary edits (#1468), so they follow the same rules. Unit test:
`RegionSaves.AClearedRegionStaysClearedAfterSaveAndLoad`.

**Inflating stored or received bytes**: use `InflateChecked` (`src/engine/inflate_safe.h`; bake cache and network sync do),
never raylib's `DecompressData`, which reads and writes out of bounds on a damaged stream (#3550).

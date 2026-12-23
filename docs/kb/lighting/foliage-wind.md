---
id: lighting.foliage-wind
title: "Foliage and wind: grass tufts, tree tiles, and the one wind field"
kind: subsystem
area: lighting
topics: [foliage, grass, trees, wind, shadows]
sources: [src/engine/foliage.h, src/engine/trees.h, src/engine/trees.h:TreeSystem, src/engine/wind.h, src/engine/wind.cpp:Wind_Bind, src/engine/scene.cpp:Scene::drawScene, src/engine/scene.h:HotShader, src/space/weather.cpp:Weather_Update, src/engine/world.cpp:SyncGrassBlockers, src/engine/world.cpp:TreeUpdateDue, src/engine/treeplants.h:TreePlantStore, src/engine/terraintool.cpp:TerrainTool_PlantDrops, "src/engine/trees.cpp:PlantId", src/space/hostserver.cpp, resources/wind.glsl, "#4325", "#4858"]
paths: [src/engine/foliage.cpp, src/engine/foliage.h, src/engine/trees.cpp, src/engine/trees.h, src/engine/wind.cpp, src/engine/wind.h, resources/grass.vs, resources/grass.fs, resources/trees.vs, resources/trees.fs, resources/data/trees.txt, src/engine/world.cpp, resources/wind.glsl]
confidence: code-verified
supersedes: []
verified: 2026-12-13 71040693 p3564-edit-cards-966-970
status: reviewed
---
Wild plants are not stored, only removals: their placement is a pure function of the seed (and terrain edits). Planted trees are records in `gTreePlants` (src/engine/treeplants.h `TreePlantStore`; saved by gamesave.cpp, sent to clients by hostserver.cpp).

**Grass (src/engine/foliage.*).** `ScatterGrass(field, meshData)` runs on the meshing worker for finest-level chunks: tufts are hashed over the chunk's triangles (7 per square metre, `kGrassPerSquareMetre`; 3 variants) and kept where grass is the dominant material, the ground is open to the sky, the slope is gentle and it is above sea level. No grass in the cells of placed parts (`Grass_SetBlockers`). The blockers are kept whole-body: `SyncGrassBlockers` (src/engine/world.cpp, called from `Planetoid::draw` when the profile has foliage) runs only on frames where some plot has non-empty `changedCells`, then rebuilds the whole `GrassBlockers` snapshot from scratch (every cell of every plot into `g.cells`, `PartBlocksSky` per cell) and `Grass_SetBlockers` replaces it. Cost is O(all of the body's part cells) per edit frame, not incremental; it then clears `changedCells` and calls `RequestRemesh` per changed plot. The `grass blockers` PROFILE_SCOPE covers it: a prime suspect for edit-frame stalls at part scale (#3564). An instance is 8 floats, packed to 16 bytes for the GPU. Drawn per chunk with `Foliage_Draw` under the `grass` HotShader (grass.vs + grass.fs), faded out by 100 m (`kGrassDrawDistance`, bench flag `--grass-dist`). Digging re-meshes the chunk and the grass there is gone. Grass casts no shadow (a ruling: `lighting.sun-shadows`). `foliageEnabled` (bench `--no-foliage`) turns foliage drawing off.

**Trees, bushes, loose stones (src/engine/trees.*, `TreeSystem` per body).** Independent of the terrain mesh, on a cube-sphere grid of 64 m tiles (`kTreeTileSize`) built on workers from the seed: 4 m cells, a forest field, survivors on grass or dirt on gentle slopes with open air above.
- Variants: wood species x 4 size classes, then 3 bush kinds x 4, then stones x 4; each variant has 3 seeded forms (`kTreeForms`). Species looks come from `resources/data/trees.txt` (`WoodSpecies_Parse`).
- Drawn instanced under the `trees` HotShader: full meshes within 400 m (`kTreeNearDistance`), simple far meshes to 2000 m (`kTreeDrawDistance`, `--tree-dist`), bushes to 300 m; beyond that the terrain shader paints canopy (`TreeCanopy`). The main view is culled on the GPU (frustum and Hi-Z).
- Shadows: draw set 1 = far-cascade casters (within 355 m of the sun axis), set 2 = near-cascade casters (115 m), through `treeDepth`; never in the wide cascade.
- `TreeSystem::update` runs on the main thread behind a gate in `worldUpdate` (`TreeUpdateDue`, #939): when the camera moved over 0.25 m (body-local), `body.edits` was swapped, or every 10th frame. So finished tile builds, planted-tree changes, regrowth and batch restarts can wait up to 10 frames. Batch rebuilds sort on a job. Tile data handed to the job is immutable (a change makes a new copy).
- Gameplay: `raycast`, `nearestPlant`, `trunksNear` (trunks are capsules), `remove(id)` (regrows as a sapling after 600 s, full size 1200 s later; removals are saved and sent to clients), `onEdit`/`onEdits` after terrain edits, `addClearing`.
- Drops are computed when felled or harvested (`TerrainTool_PlantDrops`, terraintool.cpp): a tree's log count comes from `Plant::chopSize` (trees.h), plus one sapling; bushes give fibre, sometimes berries, seeds or bitterroot; in Desert and Badlands a bush gives 2 cactus instead. Some trees also give 1 rubber.
- Tree vertex colour (`Emit`, trees.cpp): r = leaf (1) or bark (0, what drives sway), g = shade, b = loose-stone flag (255 only for stone meshes; trees.vs passes it as `fragStone`, trees.fs greys the albedo), a = baked AO (`BakeFoliageAo`). No channel is free: carrying a per-vertex value in b needs it capped below 255 and the flag derived with `step(0.999, vertexColor.b)`.

**Wind (src/engine/wind.*): one field for shaders and gameplay.** `Weather_Update` calls `Wind_SetFrame(body, playerLocal, meanLocal, storm, daily, dt)` each frame. Gusts come from a tileable noise texture with a 512 m period, sampled at the position minus the distance the air has travelled.
- Shaders: `Wind_Bind(shader, renderOrigin, slot)` sets `windOn`, `windOld`, `windTex`, `windOrigin`, `windE1`, `windE2`, `windShift`, `windMeanU`, `windAxis1`, `windAxis2`, `windStorm`, `windPeriod`. `drawScene` binds it on texture slot 10 for the tree depth, tree and grass shaders. grass.vs and trees.vs mirror the CPU formula (`windAt`).
- CPU: `Wind_At(body, local, heightAboveGround = 10 m, withTerrain = true)` in m/s, with a log height profile and terrain exposure; windmills read it (rotationsources.cpp). `Wind_Gust01` for tests and sound.

**Switches.** `RAYLIBGAME_WIND=0` (wind off; unset = on, off only when the first character is `0`), `RAYLIBGAME_WIND_888=0` (older, stronger foliage wind), `RAYLIBGAME_TREE_FORMS=0`, `RAYLIBGAME_TREE_VARIATION=0`, `RAYLIBGAME_TREE_NEAR=<m>`, `RAYLIBGAME_FOLIAGE_AO=0`, `RAYLIBGAME_FOLIAGE_AO_STRENGTH` (default 2).

**Trap:** `RAYLIBGAME_WIND` is also read in voxel.cpp as the wind-erosion parameter, so `RAYLIBGAME_WIND=0` changes generated terrain as well as the sway. An A/B of foliage wind with it compares two different worlds.

**Tests.** Unit: `Trees.ClearingReachesATileStillBuilding`, `.FormsAndSizeClasses`, `.FarMeshesFitTheirTree`, `.SmallFloraSizeClasses`, `.SpeciesDataFile`. Scenarios: `visual/small-flora` (each bush and stone class grows near the start; a class is bigger than the one below), `visual/tree-species`, `visual/hill-edge-trees`, `perf/flora-view`, `ui/pause-grass` (paused: 0 % of pixels change, so foliage sways on game time). A `wind` bench exists in main.cpp (prints "bench: wind"; its flag is unverified).

**Do not:** store wild plants; bind another texture on slot 10 in a foliage shader; change the wind formula on one side only (CPU and both vertex shaders must match); mutate a tile's instance data in place.

**Plant ids are per body.** `PlantId` (and `PlantedId`, bit 63 set, #4325) pack the tile key and cell, not the body, so two bodies make the same ids. Per-plant state is keyed by body first: one `TreeSystem` per `Planetoid`, and the host's `plantsSeen` is keyed by body id (src/space/hostserver.cpp).

**grass.vs wind is per instance.** `windAt(root)` takes the clump's root, so every vertex of a clump computes the same wind; only the `y * y` weight varies along a blade. `resources/wind.glsl` is included by grass.vs and trees.vs: a change there changes the tree shader too (#4858).

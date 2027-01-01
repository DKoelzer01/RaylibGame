---
id: lighting.plot-far-tiles
title: "Plot far tiles: farUpdate, tile bakes and the far draw passes"
kind: subsystem
area: lighting
topics: [plots, lod, performance, shadows]
sources: [src/engine/plots.cpp:PlotSet::farUpdate, src/engine/plots.cpp:PlotSetFarDraw, src/engine/plots.cpp:PlotSetFarDepth, src/engine/plotfar.h:FarTileCache, src/engine/world.cpp:Planetoid::draw, tests/scenarios/perf_parts_scale.cpp, "#3564"]
paths: [src/engine/plots.cpp, src/engine/plots.h, src/engine/plotfar.cpp, src/engine/plotfar.h, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
Past a hysteresis band (`kFarTileOnM` / `kFarTileOffM`, plotfar.h) the opaque grid parts of all plots in a body-local cube of `kFarTileM` draw as one merged solid-colour mesh (not spinning parts, .glb-drawn parts, glass or micro cells).

**Frame flow** (main thread, `Planetoid::draw`, before the per-plot draws). `PlotSet::farUpdate` syncs changed plots (`PlotFarSync`; memoised by `Plot::farVersion`, with a per-frame budget). Only the sections touched since the last sync are re-read (`Plot::farStale`). Each section keeps its own cells and merged quads (#5492). `farUpdate` then runs the hysteresis (`updateFrame`), fills `Plot::farSkipTiles` for tiles that are far and baked, uploads finished bakes and starts up to 4 bake jobs on `WorldJobs` (`JobTag::ChunkMesh`). The bake (`FarMergeCells`, `FarBakeTile`) makes no GL call, and the job holds the cache, never a `Plot`. It merges and bakes outside the cache's lock, and a dirty tile stays pending until a job starts for it.

**Draw.** `PlotSetFarDraw` (after the plot loop) draws each ready far tile once with the `farSolid` uniform on; `PlotSetFarDepth` does the same in the shadow pass. Both cull by frustum only (`kFarTileHalfDiagM`), no occlusion test. Both are friends of `PlotSet` and read its own `far` member (#5870: no address-keyed map, so the cache cannot outlive its set). Tile vertices are relative to the tile anchor in body-local axes.

**Stats** (`PlotStats`): farTileDraws, farTileTris; farDraws is something else, near sections drawn solid past `kSectionFarM`.

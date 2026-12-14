---
id: lighting.streaming-lod
title: Terrain streaming and LOD: settings, the launch budget and its switches
kind: subsystem
area: lighting
topics: [streaming, lod, terrain, performance, switches]
sources: [src/engine/world.h:LodSettings, src/engine/world.cpp:worldUpdate, src/engine/world.h:WorldStats, src/engine/world.h:SetLodZoom, src/engine/world.h:WorldIdle, tests/scenarios/perf_flyby_gaps.cpp, "docs/notes/decisions.md GL features and streaming 2026-11-13", "#1122", "#545", "#1924", "#1424", "#297"]
paths: [src/engine/world.cpp, src/engine/world.h, src/engine/voxel.cpp]
confidence: code-verified
supersedes: [lighting.switch-stream-budget]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
`worldUpdate(Scene&, float uploadBudgetMs = 3.0f)` (src/engine/world.cpp) picks the LOD nodes each body should show, asks for missing ones, and uploads finished meshes within the millisecond budget.

**LodSettings (world.h), defaults:**
- `lodFactor` 2.5 (in effect now), `detailFactor` 2.5 (the player's Terrain detail: Low 2, Medium 2.5, High 3, Ultra 4, #297). A node splits while the camera is closer than factor x node size: distance, not screen-space error (`lighting.decision-lod-rulings`).
- `fastFactor` 2.0 above 15 m/s (`fastSpeed`) until back under 10 m/s (`slowSpeed`).
- `zoom`, `zoomDir`, `zoomHalfAngle`: the telescope; set with `SetLodZoom(world, zoom, dir, halfAngle)`.
- `preloadRadius` 300 m: nodes the LOD would pick from any camera point in that radius are built in spare time and kept (0 = off).
- `cacheVertices` 8 << 20 (about 580 MB at 72 bytes a vertex), `cacheNodes` 40000.
- `farCheapFrom` 0 (cheap far shading off; `RAYLIBGAME_FAR_CHEAP` overrides).

**The launch budget (in `worldUpdate`).** Terrain density runs on the GPU in batches. Launches allowed per frame by the frame's time: 2 up to 7 ms; 1 above 7 ms; above 12 ms 1 on even frames and 0 on odd ones.
- The frame's time is the CPU busy time (`gFrameBusyMs`) only when the frame was held by the frame cap or vsync (wall time <= target x 1.1 + 1 ms); a frame past its target counts its full wall time.
- No limit (2) while `gPreloadUrgent` or `gZoomUrgent` is set, during world generation, or when a held frame has 7 ms or more to spare.
- A second cap by GPU time: batches take only the blocks that fit 2.0 ms a frame (`RAYLIBGAME_GPU_DENSITY_MS`, marked GUESS in code; 0 = off), with the same exceptions.

**Switches (plain `getenv`; the first three are off only when the value starts with `0`):**
- `RAYLIBGAME_STREAM_BUDGET=0`: no launch limit and no GPU-time cap. Use it to A/B terrain that appears late (budget too tight) or frame spikes in flight (too loose).
- `RAYLIBGAME_STREAM_BUDGET_BUSY=0`: always judge by `GetFrameTime()`, and the 7 ms spare-time exception is off too. Under a frame cap this throttles wrongly: the cap's wait counts as work.
- `RAYLIBGAME_LOD_SKIRTS=0` (voxel.cpp; skirts hide far seams), `RAYLIBGAME_LOD_ALT=0`.
- `RAYLIBGAME_BUDGET_LOG=1` (prints the choice every 2 s; on only when it starts with `1`), `RAYLIBGAME_STREAM_OLD=1`, `RAYLIBGAME_LOD_LOG` (any value), `RAYLIBGAME_HIZ_NEAR=<m>` (default 64).
- architecture.md calls this a "time budget" and writes "`_BUSY=0`"; the names above are what the code reads.

**Other limits:** `kUploadBacklogCap` 4096 (no new GPU batches while that many results wait for upload); `kBackgroundPriority` 1e7.

**Upload queue and order (world.cpp `worldUpdate`).** Worker results enter `pendingUploads`; each frame at most `kPick` of them are picked, ranked: edit-driven (negative priority, from `AfterTerrainEdits` / `RequestRemesh`) first by level (finest first), then distance from the camera to the chunk box / (1 + level), preload ring (`kBackgroundPriority`) last. The loop stops once the frame's millisecond budget is passed (it always runs at least one upload), and ring results get a smaller sub-budget (`backgroundBudgetMs`) outside the spawn preload. The GL upload itself is main-thread, in `IntegrateResult` -> `Chunk::setMesh` (object.cpp): `TerrainArena_Upload` when the arena is available, else `UploadMesh`. (#1389) Edit-driven uploads are further capped per frame (`kEditUploadsPerFrame`, world.cpp) so a placement's re-mesh burst spreads over frames; a result waiting longer than `kEditUploadStarveFrames` frames uploads regardless (`ChunkMeshData::queuedFrame` counted against `gWorldFrame`); the cap is off during world generation (`generationStart >= 0`).

**Reading state:** `GetWorldStats()` (`WorldStats`, e.g. `lodUncovered`), `WorldIdle()` (no queued or running jobs and nothing left to upload: what scenarios wait for), `BeginSpawnPreload` / `SpawnPreloadPending`, `World_TraceNode` (one node's trip through the pipeline), `RequestRemesh`.

**Game flags (main.cpp):** `--lod F` (sets `detailFactor`), `--lod-fast F`, `--preload R` (m), `--cache-verts M` (millions), `--preload-spawn`, `--bench-fly SPEED`, `--bench-walk`.

**History:** #1122 (27 FPS flying fast at 1 km altitude) brought the launch limit; #545 (LOD seams between mid and far LODs in mountains) the busy-time rule; #1924 (Low-end laptop: 20-30 fps even at Low settings) the GPU-time cap.

**Tests:** `perf/flyby-gaps` guards the busy-time rule (30 FPS cap, 60 m/s: GPU density queue peak under 5000 blocks); more in `lighting.test-map-perf-streaming`.

**Do not:** wait a fixed time for terrain in a scenario (wait for `WorldIdle()`); do not throttle by `GetFrameTime()` under a frame cap. Take A/B timings in a quiet slot.

---
id: terrain.switch-streaming
title: Streaming and LOD switches
kind: switch
area: terrain
topics: [switches, streaming, lod]
sources: [src/engine/world.cpp:UpdateLod, src/engine/world.cpp:CollectDesired, src/engine/world.cpp:worldUpdate, src/engine/voxel.cpp:AddLodSkirts, src/space/main.cpp, "#2723", "#2802", "#2370", "#258"]
paths: [src/engine/world.cpp, src/engine/voxel.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c terrain-verify
status: draft
---
Env (all in `src/engine/world.cpp` unless said):
- `RAYLIBGAME_LOD_BRIDGE=0`: no bridge nodes after a jump (#2723). Default on (off under `STREAM_OLD`).
- `RAYLIBGAME_LOD_JUMP_FADE=1`: the cross-fade after a camera jump (#2802). Default off. `RAYLIBGAME_LOD_FADE=0`:
  no LOD cross-fade.
- `RAYLIBGAME_LOD_SKIRTS=0`: no skirts (`src/engine/voxel.cpp:AddLodSkirts`, #2370). Default on.
- `RAYLIBGAME_LOD_ALT=0`: altitude does not coarsen the LOD. Default on.
- `RAYLIBGAME_STREAM_OLD=1`: streaming as before #258/#261 (no request cap, no retention). Default off.
- `RAYLIBGAME_STREAM_BUDGET=0`, `RAYLIBGAME_STREAM_BUDGET_BUSY=0`: frame-time limits on GPU batches off;
  `RAYLIBGAME_GPU_DENSITY_MS`: their budget (2.0 ms, GUESS).
- `RAYLIBGAME_UPLOAD_BUDGET_MS`: forces the upload budget (tests). `RAYLIBGAME_BUDGET_LOG=1`, `RAYLIBGAME_LOD_LOG`.

Command line (`src/space/main.cpp`): `--lod F` (detail factor), `--lod-fast F` (99 = no drop when flying),
`--preload R` (m, 0 = off), `--cache-verts M` (millions), `--preload-spawn`, `--bench-fly SPEED`.

Scenarios start with `--preload 0 --cache-verts 1` unless they pass their own (`src/space/scenario.cpp`).

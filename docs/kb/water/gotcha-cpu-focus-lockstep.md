---
id: water.gotcha-cpu-focus-lockstep
title: CPU focus/LOD/far-skip make stepped bricks machine-dependent: force them off in lockstep
kind: gotcha
area: water
topics: [fluids, cpu-tick, lod, lockstep, multiplayer, determinism]
sources: [src/engine/fluid.cpp:gCpuFocus, src/engine/fluid.cpp:gCpuLod, src/engine/fluid.cpp:gCpuFar, src/engine/fluid.cpp:FarSkip, src/engine/fluid.cpp:LodQuiet, src/engine/fluid.cpp:Fluid::Update, "#3650", "#3757"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 da2dbf0b
status: draft
---
Symptom: two machines diverge in water with identical kernels. Cause: `gCpuFocus` (the local player's body id and
body-local position, `DVec3`) is written from that player every tick in `Fluid::Update` (src/engine/fluid.cpp);
`gCpuLod` (`RAYLIBGAME_CPU_LOD`) skips quiet bricks and `gCpuFar` (`RAYLIBGAME_CPU_FAR`, `kFarMetres` 96 m) steps far
bricks every 4th tick, both measured as a distance from that focus (`FarSkip`, `LodQuiet`). Two machines whose players
stand elsewhere step different brick sets, so the water drifts apart however exact each kernel is. All three are
`EnvFlag`s, off by default.

Do: lockstep sessions (hash scenarios, MP #333) force `gCpuLod` and `gCpuFar` off and leave `gCpuFocus` unset.
The skips are tick-based and self-healing (water.cpu-tick-skipped-bricks); the focus dependence is not.

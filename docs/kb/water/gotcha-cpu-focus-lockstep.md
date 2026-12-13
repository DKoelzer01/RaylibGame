---
id: water.gotcha-cpu-focus-lockstep
title: CPU focus/LOD/far-skip make stepped bricks machine-dependent: force them off in lockstep
kind: gotcha
area: water
topics: [fluids, cpu-tick, lod, lockstep, multiplayer, determinism]
sources: [src/engine/fluid.cpp:gCpuFoci, src/engine/fluid.cpp:Fluid::SetFocusSource, src/space/hostserver.cpp:HostFluidFoci, src/engine/fluid.cpp:gCpuLod, src/engine/fluid.cpp:gCpuFar, src/engine/fluid.cpp:FarSkip, src/engine/fluid.cpp:LodQuiet, src/engine/fluid.cpp:SortedFoci, src/engine/fluid.cpp:LockstepForceSkips, "#3650", "#3924"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: draft
---
Symptom: two machines diverge in water with identical kernels. Cause: `gCpuFoci` (fluid.cpp) - a vector of
`Fluid::Focus` (body id, body-local position; one entry per player, fluid.h) - is rebuilt every tick from the
callback `Fluid::SetFocusSource` installs; the host wires it to `HostFluidFoci` (hostserver.cpp, #3924), so the
far-skip focus follows every player. `gCpuLod` (`RAYLIBGAME_CPU_LOD`) skips quiet bricks and `gCpuFar`
(`RAYLIBGAME_CPU_FAR`, `kFarMetres`) steps far bricks every 4th tick, measured as a distance from a focus
(`FarSkip`, `LodQuiet`). Machines whose players stand elsewhere step different brick sets: the water drifts apart
however exact each kernel is. LOD and far are `EnvFlag`s, off by default.

Do: lockstep sessions (hash scenarios, MP #333) force `gCpuLod` and `gCpuFar` off (`LockstepForceSkips`, #333 step 2), so the focus is never read
(the host still installs `HostFluidFoci`). The skips are tick-based and self-healing (water.cpu-tick-skipped-bricks); the focus
dependence is not. `Focus::body` is the `Planetoid::id` (what `Site::body` holds), not the network id: bridge with
`Planetoid::findNet` (worldtypes.h). Foci are ordered by `SortedFoci` (body, then x, y, z), so any input order picks the same set.

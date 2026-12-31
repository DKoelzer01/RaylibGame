---
id: water.gotcha-cpu-focus-lockstep
title: "CPU focus/LOD/far-skip make stepped bricks machine-dependent: in lockstep share them or force them off"
kind: gotcha
area: water
topics: [fluids, cpu-tick, lod, lockstep, multiplayer, determinism]
sources: [src/engine/fluid.cpp:gCpuFoci, src/engine/fluid.cpp:Fluid::SetFocusSource, src/space/hostserver.cpp:HostFluidFoci, src/engine/fluid.cpp:gCpuLod, src/engine/fluid.cpp:gCpuFar, src/engine/fluid.cpp:FarSkip, src/engine/fluid.cpp:LodQuiet, src/engine/fluid.cpp:SortedFoci, src/engine/fluid.cpp:LockstepForceSkips, "#3650", "#3924", "#333"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w1
status: draft
---
Symptom: two machines diverge in water with identical kernels. Cause: `gCpuFoci` (fluid.cpp) - a vector of
`Fluid::Focus` (body id, body-local position; one entry per player, fluid.h) - is rebuilt every tick from the
callback `Fluid::SetFocusSource` installs; the host wires it to `HostFluidFoci` (hostserver.cpp, #3924), so the
far-skip focus follows every player. Outside lockstep `Update`'s `localFocus` (this machine's player) is added too. `gCpuLod` (`RAYLIBGAME_CPU_LOD`) skips quiet bricks and `gCpuFar`
(`RAYLIBGAME_CPU_FAR`, `kFarMetres`) steps far bricks every 4th tick, measured as a distance from a focus
(`FarSkip`). `LodQuiet` reads no foci - only brick state (`b.changed`, `b.idle` against `kLodIdleMin`, neighbours' changed flags) - so it is already machine-independent. Machines whose players stand elsewhere step different brick sets: the water drifts apart
however exact each kernel is. LOD and far are `EnvFlag`s, off by default.

Do: lockstep sessions (hash scenarios, MP #333) either share the skips or force them off. Since #333 step 2b the default
is shared: `gLockstepSharedSkips` (`RAYLIBGAME_LOCKSTEP_SHARED_SKIPS`, default on) keeps `gCpuLod`/`gCpuFar` as set and
snaps the foci to a lattice (`QuantisedFoci`, `kFocusQuantumMetres`) so every peer computes the same `FarSkip` set.
With the flag off, `LockstepForceSkips` forces both off (the #333 step 2 safe path), so the focus is never read
(the host still installs `HostFluidFoci`). The skips are tick-based and self-healing (water.cpu-tick-skipped-bricks); the focus
dependence is not. `Focus::body` is the `Planetoid::id` (what `Site::body` holds), not the network id: bridge with
`Planetoid::findNet` (worldtypes.h). Foci are ordered by `SortedFoci` (body, then x, y, z), so any input order picks the same set. Skip decisions are thread-order-independent: both CPU tick paths (`CpuTickPersistent`, `CpuTick`) set `b.cpuFarSkip`/`b.cpuLodSkip` in a sequential pass over the bricks before `ParallelSlots` runs. Forcing both skips off was broader than the determinism problem requires - only `FarSkip` reads foci - which is why step 2b shares them instead.

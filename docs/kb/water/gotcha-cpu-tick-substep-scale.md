---
id: water.gotcha-cpu-tick-substep-scale
title: CpuTick(n) scales n by SubstepScale() internally; a lockstep tick completes at Update's last statement
kind: gotcha
area: water
topics: [fluids, lockstep]
sources: [src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:SubstepScale, src/engine/fluid.cpp:Fluid::Update, src/engine/fluid.cpp:LockstepAnchor, src/engine/simclock.h:SimTime, "#333"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 031bbbcc kb-factcheck-water5-3893
status: draft
---
Fluid::CpuTick(int n) scales n internally: `n *= SubstepScale()` before stepping (src/engine/fluid.cpp:CpuTick; the persistent twin CpuTickPersistent scales the same way). CpuTick(1) therefore runs exactly SubstepScale() substeps - do not multiply by SubstepScale() again at the call site. SubstepScale() returns 1 in columns mode, the FLUID_COLUMNS default; in face mode it is max(1, round(1 / CellSize())) (4 at 0.25 m cells); RAYLIBGAME_FLUID_SUBSTEP_SCALE=N forces N.

In Fluid::Update a lockstep tick's step has finished, and on every 40th tick its stamp is recorded, only at the last statement, `if (lockstep) { WaitIdle(); ... }`. gLockstepLast is advanced earlier, at the top of Update, so a tick skipped by `if (!work) return;` counts as run without reaching that statement. The counter gLockstepLast is file-static; Fluid::LockstepAnchor() sets it to -1 with gLockstepOrigin = SimTime(). SimTime() (src/engine/simclock.h:SimTime) is advanced by SimClock_EndStep, which only the frame loop (src/space/main.cpp) calls; the stamp-ring tests set gLockstepLast directly.

---
id: water.filemap-brick-host-writers
title: Host-side writers of brick cell state in fluid.cpp (the dirty-mark inventory)
kind: filemap
area: water
topics: [fluids, bricks, cpu-slots]
sources: [src/engine/fluid.cpp:Classify, src/engine/fluid.cpp:PinPondFace, src/engine/fluid.cpp:StepSpring, src/engine/fluid.cpp:LevelSite, src/engine/fluid.cpp:ApplyCommand, src/engine/fluid.cpp:PlaceOwed, src/engine/fluid.cpp:RunJob, src/engine/fluid.cpp:Fluid::Load, src/engine/fluid.cpp:Fluid::Restore, src/engine/fluid.cpp:CpuTick, src/engine/fluid.cpp:CpuTickPersistent, "#3651"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kbb2-g4
status: draft
---
The non-test, non-bench writers of a brick's `fill`/`flags`/`target`/`shut` in `src/engine/fluid.cpp`. The persistent CPU slots (`RAYLIBGAME_CPU_SLOTS`, off by default) mirror these cells and repack a brick marked `cpuDirty` or `upload`; `StateHash` recomputes one marked `hashDirty`.

- `Classify`: rewrites cells; sets `upload` and `hashDirty`, clears faces/carry/press.
- `PinPondFace`: `flags`/`target`; sets only `hashDirty` (it runs right after `Classify`, which set `upload`).
- `StepSpring`: `fill += add`.
- `LevelSite`: fill change plus `TakeKind`.
- `ApplyCommand` Pour (spreads over widening rings) and Take (inside `if (!infinite)`).
- `PlaceOwed`: `fill += add`.
- `RunJob`: film drying of sleeping bricks (inside `if (dried)`).
- `Fluid::Load`: fill and kind bits, plus `keepFill`.
- `Fluid::Restore`: whole cell arrays; sets `upload` and `hashDirty`.
- The unpack in `CpuTick` / `CpuTickPersistent`: fill and kind bits back from the kernel grid; sets `hashDirty`.

`Touch` sets `hashDirty` but not `cpuDirty`.

**Not:** do not add a new host writer of these fields without marking the brick; the slot copy or cached hash would silently go stale.

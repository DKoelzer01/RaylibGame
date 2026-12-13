---
id: water.filemap-brick-host-writers
title: Host-side writers of brick cell state in fluid.cpp (the dirty-mark inventory)
kind: filemap
area: water
topics: [fluids, bricks, cpu-slots, gpu-mirror]
sources: [src/engine/fluid.cpp:Classify, src/engine/fluid.cpp:StepSpring, src/engine/fluid.cpp:LevelSite, src/engine/fluid.cpp:ApplyCommand, src/engine/fluid.cpp:PlaceOwed, src/engine/fluid.cpp:GpuReadback, src/engine/fluid.cpp:GpuDelta, "#3651"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kb-cards
status: draft
---
Every host-side writer of a brick's `fill`/`flags`/`target`/`shut` in `src/engine/fluid.cpp`. A design that mirrors cell state (GPU grid, persistent CPU slots) must dirty-mark at each:

- `Classify`: rewrites cells; sets `b.upload = true` and clears faces/carry/press.
- `StepSpring`: `fill += add`.
- `LevelSite`: fill change plus `TakeKind`.
- `ApplyCommand` Pour (spreads over widening rings) and Take (inside `if (!infinite)`).
- `PlaceOwed`: `fill += add`.
- Publish drying of sleeping bricks (inside `if (dried)`).
- Save `Load`: fill/flags plus `keepFill`.
- `GpuReadback`: GPU mode only.

Every writer already holds the `Brick*`, so marking dirt is one bool store. `GpuDelta` returns early when `gpuMode` is false, so its `upload`/`hadSlot` fields are unused in CPU mode and a CPU slot design can reuse them.

**Not:** do not add a new host writer of `fill` without marking the brick; a mirrored copy would silently go stale.

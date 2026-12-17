---
id: tools-and-ci.test-map-gpu-alloc-teardown
title: GPU allocation and teardown tests (perf/steady-frame, perf/teardown-baseline)
kind: test-map
area: tools-and-ci
topics: [gpu, perf, scenarios]
sources: ["src/engine/gpumem.h:GpuMem_Stats", "src/engine/gpumem.cpp:GpuMem_ListTag", "src/engine/gpumem.cpp:GpuMem_DiffTags", "src/space/navigation.cpp:Nav_ReleaseMaps", "#3336", "#3439"]
paths: [src/engine/gpumem.cpp, src/engine/gpumem.h, tests/scenarios/perf_steady_frame.cpp, tests/scenarios/perf_teardown_baseline.cpp, src/space/navigation.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`gpumem.h` has test-readable counters (`GpuMem_Stats`, `GpuMem_BytesByTag`, `GpuMem_DiffTags`) that count only when `RAYLIBGAME_GPUMEM=1` (a scenario sets it in `s.env`).
- `perf/steady-frame`: after warm-up, two 300-frame windows standing still (the second after a move, a terrain edit and a time skip) must see 0 GL storage calls.
- `perf/teardown-baseline`: load, Save & Quit, load, back: live GPU bytes per tag and the object count after the second return must equal the first. When the diff fails it prints
  the "other" lists via `GpuMem_ListTag(tag)` (size, what, caller addresses): use it to name a leaked object.
Both skip under null GL, so only a real-GPU runner run proves anything. History: the minimap texture was freed only at the next world load, so the second baseline flaked;
`Nav_ReleaseMaps()` (src/space/navigation.cpp) now frees minimap and big-map textures when leaving a world (called on the Save & Quit path in main.cpp). A new texture
owned by a world-scoped object must be released on that path too.

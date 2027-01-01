---
id: terrain.test-map-streaming
title: Streaming, LOD and seam tests
kind: test-map
area: terrain
topics: [testing, streaming, lod, performance]
sources: [tests/scenarios/perf_teleport_refine.cpp, tests/scenarios/perf_flyby_gaps.cpp, tests/scenarios/visual_far_seams.cpp, tests/scenarios/visual_crack_check.cpp, "docs/notes/testing.md", "#2723", "#2321", "#2370", tests/scenarios/perf_preload_cap4.cpp, .github/workflows/selfhosted.yml]
paths: [tests/scenarios, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
The runner's tag lists do not include `perf`, `visual` or `terrain`: these run on this PC, with a slot, and timing
needs a -O3 build in a quiet window.

- `perf/teleport-refine` (tags `perf, terrain`; args `--preload 300`): six jumps of 4,000 m; asserts "eye's level 0
  drawn after a jump, worst (s)" < 2.0 (GUESS; a timing gate, reported but not judged where
`RAYLIBGAME_TIMING_GATES=0`, as on the runner). Medians and the upload time of the eye's node are metrics.
  `RAYLIBGAME_TRACE_LEVEL` chooses which level's node is traced (#2723, #2802).
- `perf/flyby-gaps` (args `--fps 30 --lod 2.5 --preload 300 --cache-verts 8`): 1,200 frames at 2 m a frame, 1,300 m
  up; asserts the GPU density queue peak < 5,000 blocks in steady flight. Uncovered-node counts are metrics. An open
  issue reports it failing on staging with about 25,000 (#2321).
- `visual/far-seams` (seed 2554, `--lod 3`, 2560 x 1440, needs rendering): cracked frames (30 or more thin sky pixels
  under the far ridge) < 5% of sampled frames (#2370).
- `visual/crack-check` (tags `visual, terrain, planet`; `--crack-check --look-down`): hole pixels < 50.
- Benches from docs/notes/testing.md: `--bench 20 --bench-fly 60` (streaming in flight), `--preload-spawn` (the spawn
  preload, timed).

`perf/preload-cap4` (the spawn preload ring finishes at `RAYLIBGAME_CPU_THREADS=4`, #4089) is the exception to
the tag rule: `selfhosted.yml` names it in the full tier's drawing list.

Unit tests do not cover `UpdateLod`. A change to selection, bridges, the preload ring or the budgets is judged by the
two perf scenarios plus a capture of a teleport and a fast flight; say which were run.

`src/engine/world.cpp` maps to `tag:frames,tag:world` in `tools/ci/scenario_map.txt`, not to the cave or worldgen
sets.

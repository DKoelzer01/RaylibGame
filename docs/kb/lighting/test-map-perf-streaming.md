---
id: lighting.test-map-perf-streaming
title: "Test map: perf budgets and streaming scenarios"
kind: test-map
area: lighting
topics: [scenarios, performance, streaming, budgets]
sources: [tests/scenarios/perf_views.cpp, tests/scenarios/perf_creatures60.cpp, tests/scenarios/perf_flyby_gaps.cpp, tests/scenarios/perf_teleport_refine.cpp, tests/scenarios/perf_telescope_hold.cpp, tools/ci/perf_budgets.txt, .github/workflows/selfhosted.yml, "#1690", "#1418", "#2368", "#2723"]
paths: [tests/scenarios, tools/ci/perf_budgets.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Budget scenes (tag `budget`, #1690).** The runner runs `tag:budget` 3 times under an exclusive GPU lock, only on a dispatch with `perf=true` (#3568); `tools/ci/perf_budgets.sh` judges the median against the GPU vendor's file, `tools/ci/perf_budgets.txt` for NVIDIA (lines `scene metric limit_ms`; `perf_budgets_intel.txt` has no entries yet, so an Intel run is only reported). The limits fit the runner's machine only. At or under: ok; up to 20 % over: a flag; more: "over", which blocks once `PERF_BUDGETS_ENFORCE=1`.
- `perf/planet-view`: frame mean 6.0 ms, p95 10.0 ms.
- `perf/creatures-60`: frame mean 3.7 ms, p95 4.4 ms, animal update mean 0.021 ms.
- `perf/water-shore` (Water's): frame mean 10.4 ms, p95 30.7 ms, water pass gpu mean 0.16 ms.
- `perf/factory-base` (Progression's): frame mean 3.2 ms, p95 3.8 ms, factory tick mean 0.044 ms.
- `perf/audio-water-cave` carries the tag but has no limit line.

**Streaming and LOD (tags `perf`, `terrain`: PC only).**
| scenario | asserts |
|---|---|
| `perf/flyby-gaps` | 1200 frames at 60 m/s under a 30 FPS cap: GPU density queue peak under 5000 blocks (over 30 000 before the fix); uncovered LOD nodes reported (#1418) |
| `perf/telescope-hold` | 64x zoom held still for 15 s: the LOD node count levels off over the last 5 s (#2368) |
| `perf/teleport-refine` | six 4 km jumps: reports the time until the eye's level-0 node is drawn, with `World_TraceNode` stages (#2723) |
| `visual/far-seams` | few sky-coloured cracks at far LOD |
| `perf/elevation-cost` | terrain elevation cost (Terrain's) |

**Other perf scenes.** PC only: `perf/sandbox-view`, `perf/idle-stand`, `perf/flora-view`, `perf/forest-view`, `perf/horizon-view`, `perf/factory-scale`, `perf/blueprint-place`, `perf/profiler-overhead`. On the runner through a second tag: `perf/creatures-20`, `perf/creatures-crowd`, `perf/creatures-crowd-200` (`creatures`), `perf/mana-field` (`world`).

**Rules.**
- Timing on the PC needs a -O3 build and a quiet slot; the agent build is -O1.
- Bench "gpu per frame" averages include loading.
- The terrain GPU path must stay bit-exact: `--test-terrain-gpu` on the runner (`lighting.contract-terrain`).
- Old streaming benches: `--bench 20 --bench-fly 60`, `--bench-walk`.

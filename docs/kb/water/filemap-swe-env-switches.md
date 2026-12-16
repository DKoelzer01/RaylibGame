---
id: water.filemap-swe-env-switches
title: "S0 shallow water: env switches, scenes and how to run them (#4176)"
kind: filemap
area: water
topics: [shallow-water, swe, env-switches, scenarios]
sources: [src/engine/swedbg.cpp:Active, src/engine/swe_scenes.cpp, src/engine/swe3d.cpp, tests/scenarios/water_swe_debug.cpp, tests/scenarios/water_swe_debug_3d.cpp, tests/scenarios/water_swe_bench.cpp, tests/scenarios/water_swe_bench_ipbf.cpp, "#4176"]
paths: [src/engine/swedbg.cpp, src/engine/swedbg.h, src/engine/envflag.h, src/engine/swe_scenes.cpp, src/engine/swe_scenes.h, src/engine/swe3d.cpp, src/engine/swe_reach.h, src/space/scenario.cpp, tests/scenarios/water_swe_debug.cpp, tests/scenarios/water_swe_debug_3d.cpp, tests/scenarios/water_swe_bench.cpp, tests/scenarios/water_swe_bench_ipbf.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 0f39cae2 kb-ipbf-knobs-update-4210
status: draft
---
Every environment switch and scenario name that drives the S0 shallow-water (swe) code, and where each is read.

## Env switches

- `RAYLIBGAME_SWE_DEBUG` - read by `swedbg::Active()` in `src/engine/swedbg.cpp`, through `EnvFlag`
  (`src/engine/envflag.h`; the two parsing styles are covered by water.gotcha-env-flag-styles). It turns on the S0
  debug overlay (the rendered 2D surface, the box's water cells, the seam overlay). Set via `s.env` by the scenarios
  in `tests/scenarios/water_swe_debug.cpp` and `tests/scenarios/water_swe_debug_3d.cpp`.
- `SWE_SCENE_DEBUG` - read by the profiling/dump branches in `src/engine/swe_scenes.cpp` and `src/engine/swe3d.cpp`
  (per-row profiles, per-pair means, per-column dumps; it also shortens some runs).
- `SWE_PROTO_DIR` - the directory the scene dumps write their PNGs to (periodic frames plus a contact
  sheet, under `<dir>/<scene>/`); read in `src/engine/swe_scenes.cpp` by the scene's frame writer, and described in
  the comment at the top of that file.
- `SWE_SLOSH_T0_S`, `SWE_SLOSH_SCALE_MM` - read only in `DefineSlosh` in `tests/scenarios/water_swe_debug_3d.cpp`
  (the slosh fast-forward start and the deviation overlay's saturation, in mm).
- `RAYLIBGAME_IPBF_TRIO` - read in `DefineIpbfE` (scenario water/swe-debug-e-ipbf) in `tests/scenarios/water_swe_debug_3d.cpp`: '1' applies the damping trio (`Ipbf::ApplyDampingTrio`, `src/engine/ipbf_solver.h`) for an A/B capture of scene E, 's' sets `settleSteps` (the trio on settled water only), `0` the pre-#4210 defaults (no blend, XSPH grid walk, scalar sums) for an A/B, and unset or any other value leaves the default config. The IPBF bench's own knobs live in water.filemap-ipbf-bench-knobs.
- `RAYLIBGAME_EROSION` - set via `s.env` by scenario water/swe-bench-d in `tests/scenarios/water_swe_bench.cpp`; read
  by the erosion/river code that finds the bench's reach, not by any swe file.

## Scenario names

Registered under `tests/scenarios/` with `SCENARIO`:

- water/swe-debug-2d - `tests/scenarios/water_swe_debug.cpp`.
- water/swe-bench-d - `tests/scenarios/water_swe_bench.cpp`: the headless perf bench on the planet river, scenes A-D.
- water/swe-bench-ipbf - `tests/scenarios/water_swe_bench_ipbf.cpp`.
- water/swe-debug-e, water/swe-debug-f, water/swe-debug-g, water/swe-debug-h, water/swe-slosh-e, water/swe-slosh-f,
  water/swe-debug-e-ipbf - all in `tests/scenarios/water_swe_debug_3d.cpp`.

## How to run

Scenes E-H are built by `swe::MakeScene(id)` (`src/engine/swe_scenes.h`, implemented in `src/engine/swe_scenes.cpp`);
the bench scenes A-C by `swe::MakeSceneA` / `swe::MakeSceneB` / `swe::RaiseDam` (`src/engine/swe_reach.h`). A scenario
runs with `<game> --scenario NAME` (`src/space/scenario.cpp`); the test harness runs the same names, so `$GAME` and
`$TESTS` take exactly the names above.

**Not:** this card does not cover the IPBF solver's own env switches, and it does not duplicate
water.gotcha-env-flag-styles (how `EnvFlag` parses its values).

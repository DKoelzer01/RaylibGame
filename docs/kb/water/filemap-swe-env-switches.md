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
verified: 2026-12-22 9d9b1628 kb-factcheck-3893-g2
status: draft
---
The environment switches and scenario names that drive the S0 shallow-water (swe) code, and where each is read.

## Env switches

- `RAYLIBGAME_SWE_DEBUG` - read by `swedbg::Active()` in `src/engine/swedbg.cpp`, through `EnvFlag`
  (`src/engine/envflag.h`; the two parsing styles are covered by water.gotcha-env-flag-styles). It turns on the S0
  debug overlay (the rendered 2D surface, the box's water cells, the seam overlay). Set via `s.env` by the scenarios
  in `tests/scenarios/water_swe_debug.cpp`, `water_swe_debug_3d.cpp` and `water_contact_spots.cpp`.
- `SWE_SCENE_DEBUG` - read by the profiling/dump branches in the unit-test code of `src/engine/swe_scenes.cpp` and
  `src/engine/swe3d.cpp` (per-row profiles, per-pair means, per-column dumps). Unit-test build only.
- `SWE_PROTO_DIR` - the directory the unit-test scene runs write their PNGs to (periodic frames plus a contact
  sheet, under `<dir>/<scene>/`); read by the frame writer in `src/engine/swe_scenes.cpp` (unit-test build only),
  and described in the comment at the top of that file.
- `SWE_SLOSH_T0_S`, `SWE_SLOSH_SCALE_MM` - read only in `DefineSlosh` in `tests/scenarios/water_swe_debug_3d.cpp`
  (the slosh fast-forward start and the deviation overlay's saturation, in mm).
- `RAYLIBGAME_IPBF_TRIO` - read in `DefineIpbfE` (scenario water/swe-debug-e-ipbf) in `tests/scenarios/water_swe_debug_3d.cpp`, and by `MakeSolver` in `water_contact_spots.cpp`: '1' applies the damping trio (`Ipbf::ApplyDampingTrio`, `src/engine/ipbf_solver.h`) for an A/B capture of scene E, 's' sets `settleSteps` (the trio on settled water only), `0` the pre-#4210 defaults (no blend, XSPH grid walk, scalar sums) for an A/B, and unset or any other value leaves the default config. The IPBF bench's own knobs live in water.filemap-ipbf-bench-knobs.
- `RAYLIBGAME_EROSION` - set to 1 via `s.env` by scenario water/swe-bench-d in `tests/scenarios/water_swe_bench.cpp`;
  read by `src/space/main.cpp` (eroded terrain, on by default; 0: noise terrain), not by any swe file.
- Study and bench knobs, not described here: `SWE_G_RUN`, `SWE_G_MAP`, `SWE_G_FROM` (swe_scenes.cpp, unit tests);
  `SWE_REACH_FILE`, `SWE_SPONGES`, `SWE_SPONGE_RATE`, `SWE_SPONGE_TAU`, `SWE_SPIN_MIN` (swe_reach.cpp, unit tests);
  `RAYLIBGAME_SWE_REACH_DUMP`, `RAYLIBGAME_SWE_BENCH_SKIP_D` (water_swe_bench.cpp).

## Scenario names

Registered under `tests/scenarios/` with `SCENARIO`:

- water/swe-debug-2d - `tests/scenarios/water_swe_debug.cpp`.
- water/swe-bench-d - `tests/scenarios/water_swe_bench.cpp`: the headless perf bench on the planet river, scenes A-D.
- water/swe-bench-ipbf, water/swe-bench-threads - `tests/scenarios/water_swe_bench_ipbf.cpp`.
- water/contact-* (S0 and IPBF contact spots) - `tests/scenarios/water_contact_spots.cpp`.
- water/swe-debug-e, water/swe-debug-f, water/swe-debug-g, water/swe-debug-h, water/swe-slosh-e, water/swe-slosh-f,
  water/swe-debug-e-ipbf - all in `tests/scenarios/water_swe_debug_3d.cpp`.

## How to run

Scenes E-H are built by `swe::MakeScene(id)` (`src/engine/swe_scenes.h`, implemented in `src/engine/swe_scenes.cpp`);
the bench scenes A-C by `swe::MakeSceneA` / `swe::MakeSceneB` / `swe::RaiseDam` (`src/engine/swe_reach.h`). A scenario
runs with `<game> --scenario NAME` (`src/space/scenario.cpp`).

**Not:** this card does not cover the IPBF solver's own env switches, and it does not duplicate
water.gotcha-env-flag-styles (how `EnvFlag` parses its values).

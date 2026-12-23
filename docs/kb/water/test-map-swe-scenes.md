---
id: water.test-map-swe-scenes
title: S0 shallow-water scenes A-H - where they live, their gates, who runs them
kind: test-map
area: water
topics: [swe, s0, scenes, scenarios]
sources: [src/engine/swe_scenes.cpp, src/engine/swe_reach.cpp, src/engine/swe.cpp, src/engine/swe3d.cpp, tests/scenarios/water_swe_bench.cpp, tests/scenarios/water_swe_debug_3d.cpp]
paths: [src/engine/swe_scenes.cpp, src/engine/swe_reach.cpp, tests/scenarios/water_swe_bench.cpp, tests/scenarios/water_swe_debug_3d.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: draft
---

S0 (#4176): the 2D kernel swe.cpp + the 3D box swe3d.cpp, joined at a seam by swe::Coupled (swe3d.h), with the E-H set-ups declared in swe_scenes.h; swedbg.cpp is the read-only debug view (RAYLIBGAME_SWE_DEBUG=1).

A-D (2D; swe_reach.cpp, notes in swe_reach.h): A a reach from a sampled field, B a reservoir with throughflow, C = A + a dam (RaiseDam), D = A+B+C stepped together (RunBenchD). Field: the planet field (scenario water/swe-bench-d) or AnalyticReach. Gates: SweReach.* (swe_reach.cpp's unit-test block) - A: first-seconds pop with the edge columns excluded, currents follow the bends, a pier eddy; B: outflow within 5% of inflow at 2 and 10 m^3/s (at 0.5 only over 0.3 of it), zero discharge stays bit-identical; C: dam arrival time vs u + sqrt(g h); D: identical hashes across thread counts, exact mass. ms-per-tick gate: the water_swe_bench.cpp header.

E-H (2D+3D seam; swe_scenes.cpp: MakeSceneE..H, geometry in the functions, descriptions in the .cpp's top comment). Gates: SweScenes.E_WaterfallIntoPool / F_RiverIntoCave / G_TwoStoreyFlood / H_UBendBetweenPools (same block): exact mass per substep (RunScene), time-averaged seam step (EXPECT_LT MeanStepUm; window = the test's stepFromS), bounded instantaneous step, scene physics (E the jet falls freely; F the chamber fills then the river flows on; G inside meets the outside level; H the pools hold the volume-derived level). HashesOneFourEight: identical hashes on 1/4/8 threads. PNG dumps: SWE_PROTO_DIR.

Scenarios: water/swe-debug-e..h, water/swe-slosh-e/f and water/swe-debug-e-ipbf (tests/scenarios/water_swe_debug_3d.cpp) draw E-H via swedbg; headers: the seam-step gates are the unit tests'. water/swe-bench-d runs A-D on the real world. water/swe-debug-2d: the 2D dam-break prototype, not one of A-H; water/swe-bench-ipbf: IPBF cost on scene E's box and test blocks, headless.

Core gates (not scenes): the Swe* tests in swe.cpp / swe3d.cpp. Ownership: water.test-map.

---
id: water.gotcha-swe-gates-live-in-code
title: Where the S0 shallow-water gates are asserted in code, and which one is not
kind: gotcha
area: water
topics: [swe, tests, gates]
sources: [src/engine/swe.cpp, src/engine/swe3d.cpp, src/engine/swe_scenes.cpp, src/engine/swe_reach.cpp, tests/scenarios/water_swe_bench.cpp, tests/scenarios/water_swe_debug.cpp, tests/scenarios/water_swe_debug_3d.cpp]
paths: [src/engine/swe.cpp, src/engine/swe3d.cpp, src/engine/swe_scenes.cpp, src/engine/swe_reach.cpp, tests/scenarios/water_swe_bench.cpp, tests/scenarios/water_swe_debug.cpp, tests/scenarios/water_swe_debug_3d.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck
status: draft
---

# Where the S0 shallow-water gates are asserted in code, and which one is not

The S0 (#4176) shallow-water gates live in code (one exception: the 8 ms budget, below), not in a gate table in the repo
docs; this card only says where the main ones are.

Legend: `swe.cpp` / `swe3d.cpp` / `swe_scenes.cpp` mean `src/engine/...`; `bench` / `debug` / `debug_3d` mean
`tests/scenarios/water_swe_...`.

- **Lake at rest**: `SweLakeAtRest.RandomBedBitExact`, `SweLakeAtRest.SteppedBedBitExact`
  (swe.cpp); `Swe3LakeAtRest.CavesBitExact`, the `Swe3Deep.*` lake tests (swe3d.cpp).
- **Start pop**: `SweLakeAtRest.NoPopFirstTwoSeconds` (swe.cpp); `Swe3LakeAtRest.NoPopFirstTwoSeconds` (swe3d.cpp);
  `SweReach.A_NoPopFirstTwoSeconds` (swe_reach.cpp); reach scene A in the report step of bench.
- **Exact mass**: `SweMass.ExactWithSourcesSinksAndEdges`, `SweMass.ExactClosedLongRun`,
  `SweMass.SourceVolumeMatchesRate` (swe.cpp); `Swe3Mass.ExactWithFallsSourcesSinks` (swe3d.cpp); the per-scene
  worstLedger checks inside each SweScenes scene test (swe_scenes.cpp); `SweReach.A_SpongeMassExactThreads` and
  `SweReach.D_AllThreeHashesAndTiming` (swe_reach.cpp); the report step of bench, debug and debug_3d.
- **Thread-count hash equality**: `SweThreads.HashIndependentOfThreadsTilesAndSleep` (swe.cpp);
  `Swe3Threads.HashIndependentOfThreads` and `SweSeam.HashIndependentOfThreads` (swe3d.cpp);
  `SweScenes.HashesOneFourEight` (swe_scenes.cpp); `SweReach.A_SpongeMassExactThreads`,
  `SweReach.D_AllThreeHashesAndTiming` (swe_reach.cpp); the bench D pass (thread list kThreads).
- **Seam step**: the time-averaged MeanStepUm gate and the bounded instantaneous worstStepUm in the SweScenes scene
  tests E to H (swe_scenes.cpp). On the automatic box `SweScenesAuto.E_WaterfallIntoPool` and
  `SweScenesAuto.H_UBendBetweenPools` assert both; `SweScenesAuto.G_TwoStoreyFloodStudy` asserts only a time-averaged
  one (worst still interval). debug_3d checks the seam ledger, not the step.
- **Currents follow bends**: `SweReach.A_CurrentsFollowBendsEddyBehindPier` (swe_reach.cpp).
- **Per-tick CPU budget** (under 8 ms per 25 ms tick at -O3): NOT asserted. The bench report step notes the figure and
  asserts only a loose guard of 100 ms; `SweReach.D_AllThreeHashesAndTiming` only prints its timing. Timing comes from
  swe::RunBenchD / swe::BenchDReport in swe_reach.cpp.

The other gates are real assertions (`EXPECT_*` in the unit tests, `c.eq` / `c.lt` in the scenarios). Fix a failing gate
in the kernel; do not disable or loosen it (unverified: no ruling found in the repo). No SWE test is DISABLED_ in the
tree.

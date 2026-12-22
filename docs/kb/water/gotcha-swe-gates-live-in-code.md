---
id: water.gotcha-swe-gates-live-in-code
title: Where each S0 shallow-water gate is asserted in code, and why none may be DISABLED_ or loosened
kind: gotcha
area: water
topics: [swe, tests, gates]
sources: [src/engine/swe.cpp, src/engine/swe3d.cpp, src/engine/swe_scenes.cpp, src/engine/swe_reach.cpp, tests/scenarios/water_swe_bench.cpp, tests/scenarios/water_swe_debug.cpp, tests/scenarios/water_swe_debug_3d.cpp]
paths: [src/engine/swe.cpp, src/engine/swe3d.cpp, src/engine/swe_scenes.cpp, src/engine/swe_reach.cpp, tests/scenarios/water_swe_bench.cpp, tests/scenarios/water_swe_debug.cpp, tests/scenarios/water_swe_debug_3d.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 6a6406603
status: draft
---

# Where each S0 shallow-water gate is asserted in code, and why none may be DISABLED_ or loosened

Every S0 (#4176) shallow-water gate is asserted in code, and there is no gate table in docs: the code below is the
whole truth, and this card only says where each gate lives.

Legend: `swe.cpp` / `swe3d.cpp` / `swe_scenes.cpp` mean `src/engine/...`; `bench` / `debug` / `debug_3d` mean
`tests/scenarios/water_swe_...`.

- **Resting-box speed and compression**: `SweLakeAtRest.RandomBedBitExact`, `SweLakeAtRest.SteppedBedBitExact`
  (swe.cpp); `Swe3LakeAtRest.CavesBitExact` (swe3d.cpp).
- **Start pop**: `SweLakeAtRest.NoPopFirstTwoSeconds` (swe.cpp); `Swe3LakeAtRest.NoPopFirstTwoSeconds` (swe3d.cpp);
  the scenario-side pop for reach scene A in the pop and report steps of bench.
- **Exact mass**: `SweMass.ExactWithSourcesSinksAndEdges`, `SweMass.ExactClosedLongRun`,
  `SweMass.SourceVolumeMatchesRate` (swe.cpp); `Swe3Mass.ExactWithFallsSourcesSinks` (swe3d.cpp); the per-scene
  worstLedger / worstSeam ledger checks inside each SweScenes scene test (swe_scenes.cpp); the report step of bench,
  debug and debug_3d.
- **Thread-count hash equality**: `SweThreads.HashIndependentOfThreadsTilesAndSleep` (swe.cpp);
  `Swe3Threads.HashIndependentOfThreads` and `SweSeam.HashIndependentOfThreads` (swe3d.cpp);
  `SweScenes.HashesOneFourEight` (swe_scenes.cpp); the bench D pass (thread list kThreads).
- **Seam step**: the time-averaged MeanStepUm gate and the bounded instantaneous worstStepUm in each SweScenes scene
  test (E to H) (swe_scenes.cpp); the seam ledger cross-checks of debug_3d.
- **3D cells with a solid bottom share** (`Swe3Share.*`, swe3d.cpp): lake at rest `LakeAtRestBitExact`; deep lakes
  over thin bottom cells `DeepLakesOverThinCellsHoldLevel`; sill `SillHoldsWaterBack`, `SillDrainsAtAnySubstep`;
  threads and sleep `MassSleepAndThreads`, `SleepExactAndSkipsQuietRows`.
- **Per-tick CPU budget**: the bench D pass and its report step (the gate value is stated in bench's header comment;
  timing from swe::RunBenchD / swe::BenchDReport in swe_reach.cpp).

Every gate is a real assertion — `EXPECT_*` in the unit tests, `c.eq` / `c.lt` in the scenarios — and a failing gate
is fixed in the kernel: never left DISABLED_, never loosened (raised threshold, widened guard, turned into a note).
One exception, by the Planner's ruling of 2026-12-22: `Swe3Share.DISABLED_DeepLakesAtCflLimitSettle` (swe3d.cpp; under
0.01 m/s at 60 s) is the target of #5363, the slow roller deep lakes keep at the CFL-limit step, limits unchanged; the fix
for #5363 turns it on again. Until then `Swe3Share.DeepLakesAtCflLimitSettleIn120s` is the gate for those 12 lakes
(under 0.01 m/s at 120 s, exact mass, equal hashes on 1, 4 and 8 threads). No other SWE gate is DISABLED_ in the tree.

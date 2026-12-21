---
id: core.test-map-determinism
title: Tests that guard determinism and bit-exactness
kind: test-map
area: core
topics: [determinism, tests, golden, hashes]
sources: [tests/scenarios/determinism_state_hash.cpp, tests/scenarios/golden_hashes.txt, src/space/scenario.h:ScenarioCtx::hashState, "src/engine/voxel.cpp:TEST(Voxel, TerrainSamplesMatchOneGoldenOnEveryPlatform)", "src/engine/voxel.cpp:TEST(Voxel, BakeInputMatchesOneGoldenOnEveryPlatform)", "src/engine/beltsim.cpp:TEST(BeltSim, FixedRunMatchesTheGoldenHash)", src/space/main.cpp, "#1015", "#1905"]
paths: [tests/scenarios/determinism_state_hash.cpp, tests/scenarios/golden_hashes.txt, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
- **Scenario `determinism/state-hash`** (sandbox; tags factory, water, determinism; env `RAYLIBGAME_FACTORY_LOCKSTEP=1`,
  `RAYLIBGAME_FLUID_LOCKSTEP=1`): digs a trench, builds a hand crank, gearbox, shaft and millstone, runs 200 factory
  ticks, hashes `edits` and `factory`; then runs a spring 15 s and hashes `water`. The hashes must equal the lines in
  `tests/scenarios/golden_hashes.txt` (`determinism/state-hash cranked edits|factory <hex>`, `... flowing water <hex>`)
  on every run and machine.
- **`c.hashState(label, subsystems)`** (scenario.h): the helper any scenario can use; subsystems `factory`, `edits`,
  `water`. No golden yet = the check fails and prints the line to add. `RAYLIBGAME_GOLDEN_UPDATE=1` passes and writes the
  updated file into the run's folder (never the checkout); copy it over and say why in the PR.
- **Unit tests** (game_tests, both CI legs): `Voxel.TerrainSamplesMatchOneGoldenOnEveryPlatform` and
  `Voxel.BakeInputMatchesOneGoldenOnEveryPlatform` (one `kGolden` constant each; failing on one leg only = the
  platforms differ, on both = a deliberate terrain change: update the constant); `BeltSim.FixedRunMatchesTheGoldenHash`.
- **`--test-terrain-gpu`** (legacy flag, needs a GPU; runner): CPU terrain = GPU terrain (`core.cpu-gpu-terrain-twin`).
- **`--cave-stats R [D]`** prints a density hash that refactors must keep (docs/notes/architecture.md, Caves).
- Fluid CPU vs GPU parity no longer exists: the GPU sim was deleted (#4907, `water.cpu-only-fluid-sim`).

A golden needs a run that repeats: call `hashState` at a moment fixed by state or tick counts, never by the wall clock.
A hash that changed is not updated to make a PR green unless the rules changed on purpose.

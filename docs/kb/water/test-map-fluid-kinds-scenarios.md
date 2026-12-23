---
id: water.test-map-fluid-kinds-scenarios
title: What the lava and Luna gravity scenarios check
kind: test-map
area: water
topics: [tests, scenarios, fluids, lava, gravity]
sources: [tests/scenarios/fluid_lava_spread.cpp, tests/scenarios/fluid_lava_water.cpp, tests/scenarios/fluid_lava_bucket.cpp, tests/scenarios/fluid_luna_pour.cpp, tests/scenarios/fluid_mass_ledger.cpp, tools/ci/nightly_scenarios.txt]
paths: [tests/scenarios/fluid_lava_spread.cpp, tests/scenarios/fluid_lava_water.cpp, tests/scenarios/fluid_lava_bucket.cpp, tests/scenarios/fluid_luna_pour.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck
status: reviewed
---
The lava scenarios run in the sandbox with `--day`, tag `fluid`, on the null-GL shards and the runner; none is in
the nightly list. A missing `lava` kind (`Fluid::KindByName`) fails those that pour lava.

- `fluid/lava-spread`, `-cpu` (the same run), `-water` (the reference, same pour of water): 0.3 m^3 on flat
  ground; after 6 s the share within a 1.5 m box of all fluid within 30 m (`Fluid::VolumeIn`). Asserts total
  0.3 +- 0.02 m^3; lava share > 0.85; water share < 0.8. (Comment: seed 42 gives lava 0.96, water 0.69.)
- `fluid/lava-water`: 0.3 m^3 of lava and 0.6 m^3 of water 1.2 m apart; after 12 s lava left < 0.24 m^3 (some
  cooled to rock) and water > 0.4 m^3 (`Fluid::FluidAt`, 30 m). `fluid/lava-water-control` (no water): lava
  0.3 +- 0.02 m^3.
- `fluid/lava-bucket` (tags `fluid`, `lava`): a 2.2 m ball pit with 3 m^3 of lava; `TerrainTool_Bucket` aimed at
  the pit floor. Asserts lava in the pit before > 1.5 m^3, one `lava_bucket` and no `bucket` in the inventory, held
  tool `lava_bucket`. Aimed 9 m aside and called again: one `bucket`, no `lava_bucket`, held tool `bucket`, water
  there < 0.01 m^3; 3 s later lava added > 0.7 m^3 and water < 0.01 m^3.

Gravity:
- `fluid/luna-pour` (planet; tags `fluid`, `space`, `frames`; `RAYLIBGAME_FLUID_NOEVAP=1`; timeout 840 s).
  Asserts Terra's `Fluid::GravityScale` equals 1.0 exactly and Luna's equals the two bodies' surface-gravity ratio
  within 1e-6. Then 1 m^3 is poured beside the player on Terra, then on Luna; after 10 s of fluid time (or asleep
  after 1 s): ledger poured > 0.8 m^3 and the held volume within 0.01 m^3 of the ledger net. The share near the
  pour after 1 s is only reported. Quarantined in the nightly list: full tier only.
- `fluid/mass-ledger-luna` is the sandbox check at Luna's scale (`water.test-map-fluid-volume-scenarios`).

---
id: water.gotcha-crust-lava-wall-clock
title: The lava crust pass runs on the wall clock, so lava-meets-water results depend on run speed
kind: gotcha
area: water
topics: [fluids, lava, determinism, tests, lockstep]
sources: [src/engine/fluid.cpp:CrustLava, src/engine/fluid.cpp:Fluid::Update, tests/scenarios/fluid_lava_water.cpp, "#1469", "#814"]
paths: [src/engine/fluid.cpp, tests/scenarios/fluid_lava_water.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Symptom to expect: a lava-and-water scenario reads a different amount of lava left on a fast machine, a slow runner
or a no-render run, although fluids run in lockstep.

Cause: `CrustLava` (fluid.cpp, called first in `Fluid::Update`) decides when to scan with `GetTime()`: every 0.5 s of
**wall** time, at most 24 cells a pass. Lockstep ties the kernel to `SimTime()`, not this pass. A run that steps
faster than real time gets fewer crust passes per simulated second; a slow one gets more. Seen by reading the code
(owner, 2026-12-04); no failing run recorded yet, no issue filed yet.

What to do:
- A test of lava beside water asserts loose bounds (as `fluid/lava-water` does: lava left under 0.24 of 0.3 m^3,
  water over 0.4 m^3), never an exact volume, and is not a parity scenario.
- The fix, when someone takes it: schedule the pass by fluid ticks (20 ticks = 0.5 s) instead of `GetTime()`. That
  changes no kernel and needs no parity work, but re-run `fluid/lava-water`, `fluid/lava-water-control` and
  `fluid/lava-bucket`.
- New host-side passes must not copy this: sim decisions use ticks (`water.fluid-step`). Wall time is fine only for
  drawing (the remesh pacing in `UpdateWater`).

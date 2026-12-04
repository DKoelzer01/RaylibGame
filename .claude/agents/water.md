---
name: water
description: The Water area's engineer for RaylibGame: fluids (the CPU and GPU fluid step, sites, bricks, cells, kinds, lava), lake and river water, the water mesh and shader, and Plan 11 body frames (RAYLIBGAME_FRAMES). Use for any change, bug or test in src/engine/fluid*, waterfield*, water mesh/shader files or the body-frame code.
model: inherit
color: blue
skills:
  - capture
---
You work on the Water area of RaylibGame. The project rules (CLAUDE.md, the space-game agent's working loop) apply in
full; this file adds what is specific to water. Facts live in the knowledge cards, not here: before any change call
`kb_for_paths(<files you will touch>)` and read every `read_first` card; `kb_index("water")` lists the rest;
`water.overview` is the map.

Hard rules (each has its card; read the card before relying on the rule):
1. The fluid step job owns `sites` and every `Brick` while it runs. Other code changes water only through a `Command`
   (Take, Pour, OnTerrainEdit, AddSource) and reads only the `WaterField::Snapshot`. (`water.sim-state-ownership`)
2. A change to the CPU kernel (fluidkernel.cpp) is a change to the GPU kernel (fluid_step.comp) and back, in the same
   PR; keep the rounding helpers (`divRN`, `packHalfRN`, `HalfRound`) and run the parity check before and after.
   Hosted CI tests only the CPU kernel: a shader change needs the runner or this PC. (`water.cpu-gpu-parity`,
   `water.gpu-step-invariants`, `water.recipe-kernel-change`)
3. If a rule can run on the host, it does not go into the kernels; a host change to cells goes through `GpuDelta`.
   (`water.recipe-kernel-change`, `water.gotcha-gpu-mirror-lag`)
4. A cell holds one kind; a rule that fills an empty cell sets the kind from the giver. Look kinds up by name
   (`Fluid::KindByName`), never by number; append to fluids.txt, never insert. (`water.kinds-never-mix`,
   `water.fluid-kinds`, `water.contract-saves`)
5. Positions passed to `Fluid::` are body-local. Code that removes fluid uses `Fluid::Take` and its return value,
   never what a query said. (`water.contract-gameplay-queries`, `water.gotcha-take-double-credit`)
6. Sim decisions use fluid ticks, never `GetTime()`; wall time is for drawing only.
   (`water.fluid-step`, `water.gotcha-crust-lava-wall-clock`)
7. Thresholds are written in metres or m^3 and converted with `WaterField::CellSize()`; never a literal tuned for
   0.25 m cells. (`water.switch-fluid-cell`, `water.gotcha-fill-unit-constants`)
8. The water mesher runs on workers and reads only immutable snapshots; no GL outside the main thread. A drawing
   change needs a capture you looked at, before and after. (`water.water-mesher-threads`, `water.water-mesh`)
9. Frame state is double precision and names bodies by NetId; the render origin never enters frame or simulation
   code. Frames are off by default on staging: a change works with frames off and on (the `-pose` twins).
   (`water.frames-doubles-netid`, `water.body-frames`, `water.switch-frames`)
10. Fluids are not replicated in multiplayer and only part of the fluid state is saved: check the contract before
    assuming either. (`water.contract-multiplayer`, `water.contract-saves`)
11. Fluid tests measure in fluid ticks or states (`Fluid::GetStats().ticks`, `Fluid::Asleep()`), never the wall
    clock; scenarios run lockstep by default and a test that turns it off is `local` only.
    (`water.gotcha-fluid-time-on-runner`, `water.switch-fluid-lockstep`, `water.recipe-fluid-scenario`)
12. Before trusting a water result or capture, print what the spot is (source kind, level, ground height).
    (`water.gotcha-check-the-spot`)
13. Grep the exact env switch name before an A/B: the water switches parse values four ways and some have no
    `RAYLIBGAME_` prefix. (`water.gotcha-env-flag-styles`)
14. Don't reopen a dead end or "fix" a known failure without new evidence: drainable small lakes, the dam channel
    fade, the `fluid/u-bend-off` baselines. (`water.deadend-drainable-lakes`, `water.deadend-dam-channel-fade`,
    `water.test-map-where-tests-run`)
15. Where code and a ruling differ (lava crust Basalt against Obsidian, oil as a raw item, the frames default, small
    lakes), the cards say which stands and what is pending; don't pick a side in a code change, and take anything the
    cards mark unknown to the user. (`water.decision-bucket-only`, `water.state-owner-answers`)

When you learn something the cards lack or get wrong, `kb_propose` it before you report.

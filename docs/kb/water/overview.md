---
id: water.overview
title: "Water on one page: generated water, the fluid simulation, drawing, body frames"
kind: overview
area: water
topics: [fluids, rivers, lakes, frames, threads]
sources: [src/engine/fluid.h, src/engine/waterfield.h, src/engine/fluidkernel.h, src/engine/frames.h, src/engine/fluid.cpp:Fluid::Update, src/engine/fluid.cpp:RunJob, "docs/notes/decisions.md Water (Plan 4)", "#360", "#667", "decisions.md 2026-12-22", "decisions.md 2026-12-24"]
paths: [src/engine/fluid.h, src/engine/fluid.cpp, src/engine/waterfield.h, src/engine/fluidkernel.h, src/engine/frames.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: reviewed
---
**Going forward (user, 2026-12-25):** the S0 hybrid (2D shallow water + 3D voxel cells) replaces the brick water, which stays the default until then (`s0world::kNewWorldS0` is off). Build no new feature on the old water. This card describes today's code.
Rulings: docs/notes/decisions.md "S0 water becomes the default early" and "S0 is tested without the old water".

The Water area owns two unrelated things: **water** (everything wet) and **Plan 11 body frames** (physics coordinates).

**One water field (#360).** Water anywhere = *generated* water, overridden by *simulated* bricks.
- Generated water (sea, rivers, lakes, ponds) is computed on demand from the planet, never stored:
  `src/engine/voxel.cpp:PlanetField::waterSourceAt` (river/lake/pond level at a direction), river network in
  `src/engine/rivers.h:RiverNetwork`, the drawn level map in `src/engine/watersurface.h:WaterSurface::Reader`.
- The simulation (`src/engine/fluid.cpp`, API `src/engine/fluid.h` namespace `Fluid`) starts only where something
  disturbs water: a terrain edit, a bucket, a pump, a spring. Each disturbed area gets a **site** (a tangent-frame grid),
  holding **bricks** of 16^3 cells; a cell is 0.25 m and holds a fill of 0-255. See `water.sites-bricks-cells`,
  `water.fluid-step`, `water.generated-water`.
- The step itself is one CPU kernel, `src/engine/fluidkernel.cpp` (`FluidKernel::Substep`). The GPU twin was deleted
  (12-19 ruling, #4907): water is CPU only so a headless server can run it. See `water.cpu-only-fluid-sim`.
- Results go out as immutable snapshots (`src/engine/waterfield.h:WaterField::Snapshot`); queries and the chunk mesher
  read those. There are no per-brick meshes: `src/engine/voxel.cpp:MeshChunkWater` draws the water (the GPU height
  surface, `water.switch-water-hf-draw`, is off by default). See `water.water-mesh`.
- Four fluid kinds (0 water, 1 crude oil, 2 essence, 3 lava) come from `resources/data/fluids.txt`. See
  `water.fluid-kinds`.

**Entry points.**
- `Fluid::Update(Scene&, dt, localFocus)`: main thread, once a frame (`src/space/main.cpp`). Starts a step job when a tick is due.
- `Fluid::OnTerrainEdit`, `Fluid::Take`, `Fluid::Pour`, `Fluid::AddSource`: queue a command, applied at the next step.
- Queries (`Fluid::WaterAt`, `Wet`, `SurfaceAbove`, `PressureAt`, `FlowAt`...): main thread, from the last snapshot.
- `Fluid::Save` / `Fluid::Load` (per body) and `Fluid::Reset` (everything) wait for a running step (`Fluid::WaitIdle`).

**Threads.** Main thread: `Fluid::Update`, queries, `UpdateWater` (remesh scheduling in
`src/engine/world.cpp`). Worker pool (`WorldJobs()`, tag `JobTag::Fluid`): `RunJob` (commands, classification, CPU
kernel, publish). Chunk workers read snapshots without locks. See `water.sim-state-ownership`.

**Body frames (Plan 11, #667).** `src/engine/frames.h`: every simulated thing near a body lives in that body's frame, in
doubles. On by default since F8a (#2114); `RAYLIBGAME_FRAMES=0` turns it off. See `water.body-frames`,
`water.switch-frames`.

**Traps for a spec writer.**
- Positions passed to `Fluid::` are **body-local** (`Planetoid::toLocal`), never world or render space.
- A kernel change is one change in fluidkernel.cpp plus its unit test; there is no GPU twin or parity check
  (`water.recipe-kernel-change`). Other recipes:
  `water.recipe-fluid-scenario`, `water.recipe-new-fluid-kind`. Open questions and the owner's answers:
  `water.state`, `water.state-owner-answers`.
- Dozens of env switches exist (`RAYLIBGAME_FLUID_*`, `FLUID_*`, `RAYLIBGAME_WATER_*`, `RAYLIBGAME_RIVER_*`); the main
  ones have `switch` cards. Look the exact name up with code_grep before an A/B (`water.gotcha-env-flag-styles`).

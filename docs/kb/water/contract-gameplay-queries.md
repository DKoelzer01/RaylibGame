---
id: water.contract-gameplay-queries
title: Water for gameplay code: the query and take/pour API and its limits
kind: contract
area: water
areas: [water, progression, ui-ux]
topics: [api, gameplay, pumps, bucket, audio]
sources: [src/engine/fluid.cpp:Fluid::FlowAt, src/engine/rotationsources.cpp, src/engine/fluid.h, src/engine/fluid.cpp:Fluid::Take, src/engine/fluid.cpp:Fluid::Pour, src/space/waterworks.cpp, src/space/ambience.cpp, src/engine/terraintool.cpp, "#392", "#393", "#1677", "#1885", "#2436", src/engine/fluid.cpp:CpuFlowResolve, src/engine/fluid.cpp:CpuFlowRead, src/engine/fluid.cpp:CpuTickPersistent, "#3650", "#3420", "#3651"]
paths: [src/engine/fluid.h, src/engine/fluid.cpp, src/space/waterworks.cpp, src/space/ambience.cpp, src/engine/terraintool.cpp, tests/scenarios/water_flow_look.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kb-cards-water-batch2-3893c
status: draft
---
Callers: buckets (`src/engine/terraintool.cpp`), pumps (`src/space/waterworks.cpp`), sources and sound
(`src/space/ambience.cpp`, `watercaves.cpp`), water wheels (`src/engine/rotationsources.cpp`), the player.

Pump intakes take water through `Fluid::Take` (`src/space/waterworks.cpp`; the factory side is `progression.contract-water`). Cave loudness (`src/space/watercaves.cpp`) and the water wheel (`src/engine/rotationsources.cpp`) read `Fluid::FlowAt`. The `FlowAt` reads in `src/space/main.cpp`'s dam-break and flow-meter benches are bench meters, not intakes.

**Water promises:**
- All of `Fluid::` is main-thread, except `GeneratedWaterValid(uint64_t body, Vector3 local)`. Positions are
  body-local.
- Queries answer from the last published step and never block: `Wet`, `Simulated`, `SurfaceAbove`, `WaterAt` /
  `FluidAt` (m^3 within a radius), `AnyWaterNear`, `PressureAt`, `FlowAt` (a discharge vector in m^3/s, not a speed; rotationsources divides it by kWheelDipArea).
- `float Take(body, local, m3, radius = 1.5f, kind = 0)` returns the volume that **will** be taken (may be less than
  asked; reserved against other takes, #1677). `float Pour(body, local, m3, kind = 0)` returns `m3`, or 0 on a body
  without a planet field; the water appears at the next step.
- `AddSource(body, local, kind, rate m^3/s, head m)`: a spring that fills to its head, then rests; one within 2 cells
  replaces the old one.
- `GetLedger()`: poured, taken, takenFree, spring, dried (m^3, #1885).

**Callers promise:**
- Use `Take`'s return value as the amount gained. One bucket is 1 m^3 (scooped when at least 0.5 m^3 came).
- `WaterAt` costs about (radius / cell)^3 cell reads: no large radii per frame (use `AnyWaterNear`, #1736).
- `FlowAt`'s first call at a place only starts a watch (0 then); it is dropped after 3 s unasked. **`FlowAt` works in CPU mode** (`FLUID_CPU=1`, a headless server) since #3650: the plain CPU tick resolves and reads
  flow watches - `CpuFlowResolve` maps each live watch to CPU cells within its radius, `FluidKernel::Substep`
  accumulates flux into watched cells, and `CpuFlowRead` (the CPU twin of `GpuFlowRead`) smooths the watched discharge
  toward the CPU-measured q (m^3/s) each tick; a FLUID_CPU=1 scenario can assert `Fluid::FlowAt > 0`
  (`tests/scenarios/water_flow_look.cpp`, #3420). Exception: `CpuTickPersistent` (#3651, RAYLIBGAME_CPU_SLOTS, off by
  default) keeps no readout - `FlowAt` stays 0 there.
- Do not expect a pour or take to show in a query in the same frame.

Test readouts (`HeadAt`, `VolumeIn`, `SteadyAt`, `Asleep`, `SourceCount`, `ReleasedReaches`) wait for the step and
lock: not for per-frame gameplay.

Missing: no `Fluid::Ready()` ("is the water near here classified yet"); #2436 (soak scenarios and a loading screen
that ends on readiness) asks for it. Proposed meaning (owner, 2026-12-04; not built, not agreed): true when no brick
within a radius of a body-local point waits for `Classify` and a snapshot was published since the last command there;
main thread, from published state, no lock on `simMx`. Until it exists, scenarios settle on `WorldIdle()` first (the
"settle" step in `tests/scenarios/fluid_lava_spread.cpp`).

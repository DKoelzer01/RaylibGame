---
id: water.filemap-swe-seam
title: "Where the S0 shallow-water code lives: 2D solver, 3D cells, seam, scenes, debug view"
kind: filemap
area: water
topics: [shallow-water, swe, seam, scenes]
status: draft
confidence: code-verified
paths: [src/engine/swe.h, src/engine/swe.cpp, src/engine/swe3d.h, src/engine/swe3d.cpp, src/engine/swe_reach.h, src/engine/swe_reach.cpp, src/engine/swe_scenes.h, src/engine/swe_scenes.cpp, src/engine/swe_tier.h, src/engine/swe_tier.cpp, src/engine/swedbg.h, src/engine/swedbg.cpp, src/engine/ipbf_solver.h, src/engine/swe_carry.cpp, src/engine/swe_state.h, src/engine/swe_state.cpp, src/engine/s0sites.cpp]
sources: ["#4176", "#4339", src/engine/swe_carry.cpp:Hybrid::carry, src/engine/s0sites.cpp:Site::swapIn, "#5814", "#6562"]
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
---

## 2D solver (namespace swe) - src/engine/swe.{h,cpp}

`Grid` (swe.h): fixed-point staggered C-grid; `Config`, `Ledger`, `StepProf` in swe.h. Step: `Grid::step`/`substep` (CFL split), passes `passVelocity`, `passMomentum`, `passOutflow`, `passTransfer`, `passColumns`, `applySources` (swe.cpp); tile sleep via `Grid::wake`/`buildProcessedList`/`forParts`; multi-grid driver `StepGrids`. 2D seam API: `Grid::exchangeSeamUm`, `Grid::addSeamMomentum`, `Grid::ledger().seam`. Unit tests (`Swe*`) at the end of swe.cpp.

## 3D cells - src/engine/swe3d.{h,cpp}

`Cells` (swe3d.h): voxel cells with momentum; `Config3`, `PortDir`, `Cells::Port`, `Cells::External`. Passes `passHeads`, `passFaces`, `passImpulse`, `passLimit`, `passCells`, `applySources` (swe3d.cpp); row sleep `wakeRow`/`awakeRows`. Seam side: `Cells::addPort`, `setExternal`, `addExternal`, `portFace`, `externalNetUm`, `ledger().ports`. Tests: Swe3* and SweSeam.* at the end of swe3d.cpp.

## Seam - `Coupled` (swe3d.h; swe3d.cpp)

`Grid&` + `Cells&` + box origin (ox, oy): box cell (i, j, *) sits over 2D column (ox+i, oy+j). `autoPorts(lateral, down)` joins the side and bottom faces to external columns; `step`/`substep` step both sides in lockstep; `seamErrorUm()` = 2D seam ledger + 3D port ledger (swe3d.h); `externalFor` maps a 2D column to its `External`.

## S0 window moves - src/engine/swe_carry.cpp

`Hybrid::carryColumns` / `Hybrid::carry` take the columns a new window shares with the old one over the same rock, with momentum (`Grid::carry`, `TierMask::carry`, `Cells::adoptPorts`, the rebinding `Coupled` constructor). Caller: `s0sites::Site::swapIn`. Add new per-box, per-grid or per-mask sim state to carry as well as to `Hybrid::adopt` (absorb/crop), or it restarts at a window move. A box column over another floor only keeps its cells and momentum (`Cells::fitColumnUm`, #6562); one over other rock is set anew by swapIn: water that passes its lid goes over it (`setStackedUm`), what the column has no room for goes to the columns round it (`Site::pourOff`). Do not call `evaluate()` after a carry: the next tick does, and an extra one ages the mask's counters. Tests: SweCarry.*, `S0Sites.ARiverWithAFallFlowsOnThroughTenMoves` (s0sites.cpp).

## Saved state - src/engine/swe_state.{h,cpp}

`Hybrid::captureState` / `restoreState` (`Grid`, `Cells`, `TierMask` have their own) write the whole moving state between two ticks and put it into a Hybrid over the same ground: the next tick is bit-identical (#6368). Add new sim state there too. The S0 save uses it (`Site::captureMotion`, `restoreMotion`): it is refused, and the water starts at rest, unless the load builds the same beds and walls to the bit, so a dig is scanned on the source's own axes (`World::ScanEdited`, #6562). Tests: SweState.*.

## Reach scenes A-D - src/engine/swe_reach.{h,cpp}

2D-only scenes (A and C a river reach, B a 50 m reservoir): `ReachField` (caller's bed and level), `MakeSceneA`, `MakeSceneB`, `RaiseDam` (C = A plus a dam), `AnalyticReach`/`AnalyticPier` for tests. Bench `RunBenchD`/`BenchD`/`BenchDReport` steps A, B and C together. Tests SweReach.A_*..D_*.

## Seam scenes E-H - src/engine/swe_scenes.{h,cpp}

`SceneRig` (Grid + Cells + Coupled + ox, oy, seconds); `MakeScene(id)`: 'E' waterfall into a pool, 'F' river into a cave, 'G' two-storey flood, 'H' U-bend between pools; `SceneEvents` replays the per-tick events. `MakeAutoScene` (E, G, H) places the box by the tier mask (`swe::Hybrid`, src/engine/swe_tier.{h,cpp}). Unit-test-only drivers in swe_scenes.cpp: `RunScene`, `HashOf`, `Render`, `WritePng`, `Frames`. Tests SweScenes.E_..H_, HashesOneFourEight.

## Debug view - src/engine/swedbg.{h,cpp} (namespace swedbg)

Switch RAYLIBGAME_SWE_DEBUG (`Active()`); the game-side entry is `swedbg::Draw3D` in `world.onDraw3D` (src/space/main.cpp), a no-op when the switch is off - no gameplay code calls the solver. In: `Load(Grid*)`, `Load3D(Cells*, ox, oy)`, `LoadParticles(Ipbf::Solver*, ...)`; `Step` builds the view, `Track` only updates the level means (deviation mode). Out: `BuildSurfaceQuads` (2D quads), `BuildCellView`/`CellView` (boxes: water, rock, bed, seam, dev2d, particles), `View()`; toggles `SetSeamOverlay`/`SetFallingSheet`/`SetDeviation`; helpers `BoxColumnLevelM`, `Place`, `WetCount`/`CellCount`/`DrawCount`. Tests SweDbg.* at the end of swedbg.cpp.

## IPBF and scenarios

IPBF alternative box: src/engine/ipbf_solver.h (`Ipbf::Solver`, `Ipbf::SceneE`). Scenario files (tests/scenarios/): water_swe_bench.cpp `water/swe-bench-d`; water_swe_bench_ipbf.cpp `water/swe-bench-ipbf`, `water/swe-bench-threads`; water_swe_debug.cpp `water/swe-debug-2d`; water_swe_debug_3d.cpp `water/swe-debug-e..h`, `water/swe-slosh-e/-f`, `water/swe-debug-e-ipbf`.

IPBF and the S0 water exchange no mass: no code turns cells into particles or back. `Cells::exchangeTierUm` moves water between 2D columns and 3D cells (`swe::Hybrid::rebuild`), not particles. swedbg.cpp only draws `Ipbf::Solver` (`LoadParticles`).

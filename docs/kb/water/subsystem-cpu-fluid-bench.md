---
id: water.subsystem-cpu-fluid-bench
title: "The CPU fluid bench harness: RunCpuBench, BenchScene, the headless flags"
kind: subsystem
area: water
topics: [fluids, benches, cpu-tick, testing]
sources: [src/engine/fluid.cpp:RunCpuBench, src/engine/fluid.cpp:BenchScene, src/engine/fluid.cpp:PublishBenchScene, src/engine/fluid.cpp:publishBrick, src/engine/fluid.h:CpuBenchResult, src/space/main.cpp, src/engine/fluidkernel.cpp:headNow, "#747", "#3650", "#472"]
paths: [src/engine/fluid.cpp, src/engine/fluid.h, src/space/main.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
verified: 2026-12-13 98350d9f kb-water-cards-3893h
status: draft
---
**Fluid::RunCpuBench** (`bool lake, int ticks, int repeats, int bricks = 36`, fluid.cpp, declared in fluid.h) returns `Fluid::CpuBenchResult`: the ms list per tick (repeats concatenated), `awakeMean`, `lodSkippedMean` and `farSkippedMean` (#3757), `volumeStart` / `volumeEnd` in m^3, `massOk` (every repeat ended with its own start's water), and the slots / lod switches as the run saw them.

**BenchScene(lake, bricks)** builds an n x n grid of 4 m bricks (n = ceil(sqrt(bricks))) on BenchGround, Classify's each brick, sets every brick ready and active, and wires nbr[0..3] between horizontal neighbours. Water rows z = 1..kbenchWaterTop are filled 255 on open cells: every column when lake = true, the west half (bi < n/2) when lake = false (the dam-break scene; the canal and river scenes are BenchCanalScene, run by the steady bench). The dam bench has no capped cells (flat BenchGround, no structures), so the pressure pass is inert there: a dam-scene A/B measures head cost and the wake flag only (`g.flags[slot] |= 1u` when a head moves past `p.wakeUnits` or its `kConfined` bit flips), never pressure movement.

**Each tick** runs CpuTick(3) and prints the host sections and the kernel passes (kPassNames: pass0-fall, pass1-plan, pass2-apply, pass3-move).

**The publish bench** is `Fluid::RunPublishBench(bricksPerSide, ticks)`, built by PublishBenchScene, whose bricks may be born asleep (ready = true, active = false, idle = kSleepSteps + 1), so the bench measures publishing with every brick asleep.

**Headless flags** in src/space/main.cpp: `--bench-fluid-cpu` and `--bench-fluid-cpu-lake` [TICKS] [REPEATS] [BRICKS] (#3650; `--bench-fluid-cpu-dam` selects the dam scene through env switches, `--bench-fluid-cpu-asleep` [TICKS] [REPEATS] [STILL] runs the asleep scene), `--bench-fluid-cpu-canal` and `--bench-fluid-cpu-river` [TICKS] [REPEATS] [STRUCTURES] (#747), `--bench-fluid-cpu-reservoir` [TICKS] [REPEATS] (#747): the reservoir throughflow bench, Q m^3/s from RAYLIBGAME_BENCH_RESERVOIR_Q (default 2), `--bench-fluid-publish` [BRICKS_PER_SIDE] [TICKS] (#472). The cpu, steady and asleep benches exit 0 only when every repeat conserved the water mass (massOk ? 0 : 1); the reservoir bench exits 0 only when every tick conserved (firstImbalanceTick < 0); `--bench-fluid-publish` exits 0 unconditionally - it measures publish cost, not conservation.

**The reservoir bench** (#747) runs `Fluid::RunReservoirBench(ticks, repeats)` (fluid.h) over `BenchReservoirScene(q)`: 13 x 13 x 2 bricks of 4 m, water prefilled to 3.75 m (cells z 1..15 of the lower level), 11 springs at the west end (ci 17, ck 1, head 24 cells) sharing q through the fluid.cpp:1269 per-step formula, 11 sink columns at the east end (bi 11, Idx(14, 8, z), kSource | kStatic | kSink, target 0) counted through one Site::Release's sinkUnits (fluid.cpp:3523). The bench replicates the step job's spring cadence locally (stepAcc += kSubsteps * (kTickSeconds / 0.05), fluid.cpp:1690-1696, ns springs steps then one CpuTick(3) per tick) because a bench calls CpuTick directly, never the step job. Exact mass under flow: every tick's BenchVolume equals start plus ledgerUnits[kLedgerSpring] minus releases[0].sinkUnits, in fill units (test FluidCpuBench.ReservoirSceneBuildsAndConservesMassAtQ2).

**RAYLIBGAME_BENCH_FOCUS_OFFSET** is read inside RunCpuBench (#3757) - the precedent for an env-driven bench option. A new env read in fluid.cpp must be classified in the kNonSim list of the FluidSimSwitchAudit unit test (`water.contract-fluid-sim-switches`). Complements `water.subsystem-cpu-bench-harness`.

**What the bench never runs:** `RunCpuBench` calls only `CpuTick(3)` per tick, never the game's step job or its publish path, so the game-side sleep rules never fire in a bench: `Brick::steady` is set only in `publishBrick`'s settle window (#674; `water.invariant-cpu-settle-net-current`) and flat sleep (#2762) lives there too, so a bench census steadyMean is structurally 0 - comparing the bench census with game-side steady or flat-sleep behaviour is a category error. The bench's only sleep path is `CpuTick`'s idle rule (`idle += n` substeps past `kSleepSteps`). Evaporation never fires either (`water.subsystem-cpu-bench-harness`), and waking is only the CPU tick's own wake loops (`water.gotcha-fluid-search-anchors`).

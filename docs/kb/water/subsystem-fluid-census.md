---
id: water.subsystem-fluid-census
title: "The fluid census: class chain, wake reasons and the stable-fill streak"
kind: subsystem
area: water
topics: [fluids, census, diagnostics]
sources: [src/engine/fluid.cpp:CensusCollect, src/engine/fluid.cpp:FluidCensusPrint, src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:CensusBuildRoleTab, src/engine/fluidkernel.cpp:RunPass, src/engine/fluidkernel.cpp:colPair, "#747"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 20369d93
status: draft
---
`gFluidCensus` (`EnvFlag` `RAYLIBGAME_FLUID_CENSUS`) gates `CensusCollect`, a read-only pass at the end of both CPU tick paths: the old `CpuTick` path, and `CpuTickPersistent` since #747 (before that only the old path counted). `FluidCensusPrint` prints one block every `kCensusPrintEvery` ticks (not while `gTickTiming`).

**Class chain:** first match wins and ends in the catch-all `clsOther`: a brick with a nonzero flow vector that is not steady, settled, deep-calm or thin lands there, so a large `clsOther` share does not mean "moving water". `clsNoFlow` needs exactly zero flow vectors (`noFace`/`noCurrent`). `clsSteady` reads `Brick::steady`, which is set only in `RunJob`'s publish lambda (the CPU path too, but not by the tick itself), so a bench that ticks directly reads `steady` 0.

**Stable-fill streak:** `Brick::censusHash` / `censusStreak` (census-only, never saved, not in the state hash) count consecutive ticks with identical fill, flags and shut bytes (not flux); the census counts wet bricks at streak >= 1, >= 10, >= 40, each split by nonzero flow and by film cells. Counted before the class chain's `continue`s; percentages divide by processed bricks.

**Roles and the tail window (#747):** per processed brick the census diffs each non-solid cell's fill against `gCensusPrev` (a side table keyed by brick address, 4 KiB per entry, filled only while RAYLIBGAME_FLUID_CENSUS is on; an entry also keeps its brick's bi, bj, bk, a mismatch means "no previous fill", and `CensusCollect` drops entries not refreshed for 600 ticks; `Brick` itself carries nothing: its size is pinned by `FluidCensus.BrickCarriesNoCensusPrevFill`; the state hash never sees it) and buckets the change: draining (wet -> 0), filling (0 -> wet), else interior when the cell above is solid (a lid confines it), else surface (no wet cell above), bed (wet above, none below), interior (wet both). The previous fill is refreshed only on ticks a brick is in the list, so a brick that sat out some ticks reports its whole gap as one change. A `kSource | kStatic` source column never shows up in these counts: static cells keep their fill. A 100-tick ring (`ringProc`, `ringS1/10/40`) feeds the "stable fill last N ticks" line, which therefore reads the steady state while the whole-run line is diluted by the start-up transient. On `--bench-fluid-cpu-canal-steady` (walled, lidded, full: no free surface) after the 100-tick settle every change is interior, ~1000 cells a tick, and the last-100 stable share is 0 (see `water.gotcha-cpu-rig-pitfalls`).

**Wake bit 0 is not "fill changed":** column-pair flow plans and moving pressure heads in `fluidkernel.cpp` set it too.

**Tests:** a still pool on the persistent path must reset `active = true` and `idle = 0` per tick: `CpuTick(3)` adds `SubstepScale()` to idle and `kSleepSteps` sleeps a quiet brick near tick 40. A rig pool with headroom (8 cells deep, empty above) kept changing fill every tick for 80+ ticks (volume held), so no streak builds; the tests use brim-full bricks.

**Cell-visit roles (#747):** while the census is on, each tick sets `FluidKernel::SetVisitRoleHook(CensusVisitRole)` around its substeps (both CPU tick paths; cleared after, and the kernel reads the hook once per slot into a bool, so off it costs one pointer read per slot per pass). The hook is called before every `ps.cell` that `RunPass` makes (so the dry-cell group skip is respected: only visited cells count) and adds to `gCensusVisits`: `total`, `other`, `role[5]`, `pass[4]` (atomics: job workers call it). `FluidCensus::Reset()` zeroes them. `CensusBuildRoleTab` fills one byte a cell per listed slot once per tick, per column over each maximal wet run (not solid, fill > 0): its bottom is the **bed**, its top two cells **top2** (the bed wins a one-cell run), a remaining inner cell holding all its room (`fill >= 255 - shut`) is **confined** when the cell above the run is solid, else **open-interior-full**; a dry non-solid cell with a wet face neighbour (this brick or across the edge) is **dry-border**. Any other visited cell (solid, far dry, a partly filled inner cell) counts as **other**. The two print lines: `cell visits by role (% of visits): bed .. top2 .. open-interior-full .. confined .. dry-border .. other ..  visits N` and `cell visits by pass: fall .. plan .. apply .. move ..` (pass index 0 fall, 1 plan, 2 apply, 3 move; the roles sum to `visits`, so do the passes). `TickFused` is not instrumented, so a run through it reads zero visits. Review fixes in the same PR: confined tested the cell above each inner cell (always 0) and a one-cell run read as top2, not bed.

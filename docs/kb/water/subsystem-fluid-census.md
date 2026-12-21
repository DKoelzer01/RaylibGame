---
id: water.subsystem-fluid-census
title: "The fluid census: class chain, wake reasons and the stable-fill streak"
kind: subsystem
area: water
topics: [fluids, census, diagnostics]
sources: [src/engine/fluid.cpp:CensusCollect, src/engine/fluid.cpp:FluidCensusPrint, src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluidkernel.cpp:colPair, "#747"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8e0fc7f1
status: draft
---
`gFluidCensus` (`EnvFlag` `RAYLIBGAME_FLUID_CENSUS`) gates `CensusCollect`, a read-only pass at the end of both CPU tick paths: the old `CpuTick` path, and `CpuTickPersistent` since #747 (before that only the old path counted). `FluidCensusPrint` prints one block every `kCensusPrintEvery` ticks (not while `gTickTiming`).

**Class chain:** first match wins and ends in the catch-all `clsOther`: a brick with a nonzero flow vector that is not steady, settled, deep-calm or thin lands there, so a large `clsOther` share does not mean "moving water". `clsNoFlow` needs exactly zero flow vectors (`noFace`/`noCurrent`). `clsSteady` reads `Brick::steady`, which is set only in `RunJob`'s publish lambda (the CPU path too, but not by the tick itself), so a bench that ticks directly reads `steady` 0.

**Stable-fill streak:** `Brick::censusHash` / `censusStreak` (census-only, never saved, not in the state hash) count consecutive ticks with identical fill, flags and shut bytes (not flux); the census counts wet bricks at streak >= 1, >= 10, >= 40, each split by nonzero flow and by film cells. Counted before the class chain's `continue`s; percentages divide by processed bricks.

**Roles and the tail window (#747):** per processed brick the census diffs each non-solid cell's fill against `gCensusPrev` (a side table keyed by brick address, 4 KiB per entry, filled only while RAYLIBGAME_FLUID_CENSUS is on; an entry also keeps its brick's bi, bj, bk, a mismatch means "no previous fill", and `CensusCollect` drops entries not refreshed for 600 ticks; `Brick` itself carries nothing: its size is pinned by `FluidCensus.BrickCarriesNoCensusPrevFill`; the state hash never sees it) and buckets the change: draining (wet -> 0), filling (0 -> wet), else interior when the cell above is solid (a lid confines it), else surface (no wet cell above), bed (wet above, none below), interior (wet both). The previous fill is refreshed only on ticks a brick is in the list, so a brick that sat out some ticks reports its whole gap as one change. A `kSource | kStatic` source column never shows up in these counts: static cells keep their fill. A 100-tick ring (`ringProc`, `ringS1/10/40`) feeds the "stable fill last N ticks" line, which therefore reads the steady state while the whole-run line is diluted by the start-up transient. On `--bench-fluid-cpu-canal-steady` (walled, lidded, full: no free surface) after the 100-tick settle every change is interior, ~1000 cells a tick, and the last-100 stable share is 0 (see `water.gotcha-cpu-rig-pitfalls`).

**Wake bit 0 is not "fill changed":** column-pair flow plans and moving pressure heads in `fluidkernel.cpp` set it too.

**Tests:** a still pool on the persistent path must reset `active = true` and `idle = 0` per tick: `CpuTick(3)` adds `SubstepScale()` to idle and `kSleepSteps` sleeps a quiet brick near tick 40. A rig pool with headroom (8 cells deep, empty above) kept changing fill every tick for 80+ ticks (volume held), so no streak builds; the tests use brim-full bricks.

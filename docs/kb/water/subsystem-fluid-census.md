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
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
`gFluidCensus` (`EnvFlag` `RAYLIBGAME_FLUID_CENSUS`) gates `CensusCollect`, a read-only pass at the end of both CPU tick
paths (`CpuTick` and `CpuTickPersistent`, #747). `FluidCensusPrint` prints one block every `kCensusPrintEvery` ticks (not
while `gTickTiming`).

**Class chain:** first match wins: solid, dry, no-flow, steady, settled, deep-calm, thin, else `clsOther`. So a large
`clsOther` share does not mean "moving water". `clsNoFlow` needs exactly zero flow vectors (`noFace` / `noCurrent`).
`clsSteady` reads `Brick::steady`, which only `RunJob`'s publish lambda sets, so a bench that calls `CpuTick` directly
reads 0.

**Stable-fill streak:** `Brick::censusHash` / `censusStreak` (census-only, never saved) count consecutive ticks with
identical fill, flags and shut bytes (not flux). Wet bricks at streak >= 1, >= 10, >= 40 are counted, each split by
nonzero flow and by film cells, before the class chain; percentages divide by processed bricks. A brick asleep or
LOD/far-skipped is not in the census list: its streak freezes and it leaves the denominator, so bricks that settle drop
out instead of adding stable ticks.

**Roles (#747):** each non-solid cell's fill is diffed against `gCensusPrev` (a side table keyed by brick address, 4 KiB
of fill per entry plus the brick's bi, bj, bk; a mismatch means no previous fill; entries not refreshed for 600 ticks are
dropped). `Brick` carries nothing (`FluidCensus.BrickCarriesNoCensusPrevFill` pins its size). A change is draining
(wet -> 0), filling (0 -> wet), else interior under a solid lid, else surface (no wet cell above), bed (wet above, none
below) or interior. A brick that sat out ticks reports the whole gap as one change.

A 100-tick ring feeds the "stable fill last N ticks" line, which leaves out the start-up transient that dilutes the
whole-run line.

**Wake bit 0 is not "fill changed":** planned column-pair flow (bit 7 instead under `gFlowSplit`) and a moving pressure
head in `fluidkernel.cpp` set it too.

**Tests:** to keep a still pool on the persistent path awake, reset `active = true` and `idle = 0` each tick:
`CpuTick(3)` adds `3 * SubstepScale()` to `idle`, and past `kSleepSteps` (120) a quiet brick sleeps. The streak test
fills every open cell to 255.

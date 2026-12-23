---
id: water.fluid-step
title: "How a fluid tick runs: clock, job, kernel, publish, sleep"
kind: subsystem
area: water
topics: [fluids, jobs, threads, cpu]
sources: [src/engine/fluid.cpp:kSleepSteps, src/engine/fluid.cpp:Fluid::Update, src/engine/fluid.cpp:RunJob, src/engine/fluid.cpp:TicksDue, src/engine/fluidkernel.h:FluidKernel::Substep, "#366", "#1425", "#654", "#674", "#675", "#747"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.h, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w1
status: reviewed
---
**Clock.** `Fluid::Update` adds the frame's `dt` to an accumulator. A tick is `kTickSeconds` = 25 ms. A new job starts
only when the last one finished (`running`); a long frame runs the ticks that fell due in one job (`TicksDue`, at most
`kMaxCatchUp` = 8 ticks = 0.2 s; the leftover is capped at 0.1 s, so under load the water falls behind wall time).
In lockstep (`water.switch-fluid-lockstep`) ticks follow `SimTime()` instead and the frame waits for the step.

**Barrier waits.** `Fluid::WaitIdle` and every `ParallelParts` barrier wait through `SpinWaitBackoff` (jobsystem.h):
yield up to `kBackoffYields` times, then pause-spin rounds (x86 `pause`, one `yield` per round) until done - it never
sleeps and never blocks on an OS wait, so a wait ends within one pause round of the last worker finishing, and the
periodic yield keeps a capped pool's spin off the core (#747). A `sleep_for` shorter than one Windows timer tick costs
the whole tick (~15.6 ms measured): PR #4095's 50 us sleep steps made the ~15 fan-outs a tick do cost 231 ms instead
of 35 ms, which is why the helper never sleeps.

**Per tick.**
1. `Update` (main thread): `CrustLava`, `UpdatePartSnaps` (build parts as solid), then decides if there is work
   (commands, pending bricks, an awake or changed brick, a spring that wants water, the film-drying pass every 80
   ticks = 2 s); nothing to do = no job. It snapshots each body's field, edits, parts and gravity scale into `refs`.
2. The job is submitted: `WorldJobs().submit(-0.5f, ...)`, tag `JobTag::Fluid`.
3. `RunJob` (worker, holds `simMx`): applies the commands (`ApplyCommand`), classifies up to `InitPace(pending)` queued (24 while `pending <= kInitSmallQueue` = 48, else 4; `RAYLIBGAME_FLUID_INIT=<n>` forces n; #3618, #3635; a fixed 4 left poured water unclassified, 24 on a large queue stalled the step about 70 ms)
   bricks in parallel (`Classify`), steps springs and the levelling pass (`LevelSite`, see `water.levelling`), runs
   `CpuTick` (the kernel substeps), then publishes.
4. Publish: per brick on the workers; a new `WaterField::Snapshot` shares unchanged bricks, and the changed boxes go out
   as `WaterField::Dirty` so chunks redraw.

**Rates.** With column flow on (default) the kernel runs 3 substeps a tick = 120 a second (`kSubsteps` = 3 counts per 50 ms), `Params::dt` = 1/120 s. The host's step
counter (springs, levelling) advances 1.5 a tick = 60 a second. `Fluid::SetSpeed(n)` multiplies both (tests).
A substep is four kernel passes with column flow on (`water.cpu-only-fluid-sim`). Kernel rate hoists keep the multiplication order: the flow expressions are left-associative (`q * p.dt * p.units` in fluidkernel.cpp); hoisting `p.dt * p.units` into one constant re-associates the product and changes float rounding (#747). Only pure lookups and index math hoist freely.

**CPU only.** The GPU fluid step is deleted (12-19 ruling, #4907; PR #4925), so a client and a headless server run the
same kernel and there is no mode to decide. The host's bricks are the only copy: CPU-side changes write the cells
directly. Where a comment in fluid.cpp still says "GPU mode", read it as removed code (`water.cpu-only-fluid-sim`).

**CPU ring trim.** In the default CPU path (`CpuTick`; `gCpuSlots`, `RAYLIBGAME_CPU_SLOTS`, off), pass 1 lists a neighbour only when `active` or `RunsBeside`: solid rock (`statSolid == B3`; never trimmed) and a dry brick above (`fc == 5`, `statKinds == 0`) are read-only ring. `RingTrimSkip` skips even the packing of a quiet-dry brick (`statSet`, `statKinds == 0`, `statSolid == 0`, `!changed`) whose ready neighbours are all quiet-dry (face 4 skipped: the brick below reads upward); `RAYLIBGAME_FLUID_RING_TRIM` (default on) gates it. A skipped brick never gets a `cpuSlot` (`add` is not called).

**Flow watch.** `CpuFlowResolve` skips a watched cell that has no slot (`Site::cell` fails or `cpuSlot < 0`). `Fluid::StateHash` hashes each brick's fill, flags, target, shut and `check`, plus sim state (`active`, `settled`, `idle`, carry, faces and more: `BrickHash`); a write to any hashed field must set `hashDirty`.

**Sleep.** A brick sleeps when it saw no change for more than `kSleepSteps` = 120 kernel substeps: **about 1 s** (the counter adds 3 a tick). It sleeps as `settled` when, over a `kSettleSteps` = 180-step (3 s)
window, no cell moved more than `kSettleDiff` (1.6 cm = 16 units at 0.25 m; `SettleDrift` lets a few outlier cells swing more), its volume held and it carried no net current. A surface flat for `kFlatSleepSteps` also sleeps it (`FlatSleepDue`, on by default; `water.invariant-flat-sleep-gates`). Commands wake it (`Touch`), an edit
reclassifies it (`Classify` sets it active), and a changed neighbour or a neighbour's face request sets
`active = true; idle = 0`. `steady` (stable levels, net current over `SteadyNet()`, keeps running) is not
a GPU thing: since #674 the guard is `!lockstep`; lockstep pins `SteadyNet()` to its default
(`water.invariant-cpu-settle-net-current`). With persistent slots on (`RAYLIBGAME_CPU_SLOTS`, off by default) sleeping bricks give their slot back after
`kSlotKeepTicks` = 80 ticks (2 s); the default `CpuTick` rebuilds slots every tick.
The slot release itself - the `// Release walk` in `CpuTickPersistent` (fluid.cpp), which returns bricks idle past
`kSlotKeepTicks` to `cpuFree` - stays serial on purpose: it walks the `cpuOwners` table and mutates shared
slot-allocation state (`cpuOwners`, `cpuFree`, `cpuNbrDirty`, `Brick::cpuSlot`) under `simMx`, not per-cell numeric
work, so a fan-out would add a barrier per tick and buy nothing.

**Drying.** Kernel (awake bricks), about every 20 s (`kEvapEvery` = 2400 substeps): a resting film on the ground under
`filmEvapUnits` (20 units at 0.25 m) goes to zero (`water.switch-film-evap`); above that, under the kind's spread limit, it loses a unit. Host (sleeping bricks, every 2 s): specks of 1-2 units go; every 20 s films and puddles
under `kPuddleDryDepth` = 5 cm lose a unit. Deeper pools never dry (`water.decision-fluid-rulings`).
`RAYLIBGAME_FLUID_NOEVAP=1` turns both off. Both kernel evaporation branches (resting-film thinning and the
below-depth film rule) write the cell's fill directly and never touch the mass ledger; the host-side dry pass is the
only place that records dried water (`kLedgerDried`). Any ledger or scenario assertion on total water must account for
kernel evaporation separately.

Do not: read or write `sites` outside `simMx`; call `GetTime()` for sim decisions in new code (lockstep runs must
repeat); add a second implementation of a kernel rule.

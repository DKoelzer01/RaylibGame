---
id: water.gotcha-phasebarrier-claim-drains
title: The fan-out claim loop must drain nextUnit: one claim per participant deadlocks a capped pool
kind: gotcha
area: water
topics: [fluids, jobs, threads]
sources: ["docs/notes/water-one-fanout-per-tick.md", "src/engine/jobsystem.h:ParallelParts", "src/engine/fluidkernel.cpp:PhaseBarrier", "#747"]
paths: [src/engine/fluidkernel.cpp, docs/notes/water-one-fanout-per-tick.md]
confidence: session-claim
supersedes: []
verified: 2026-12-13 fluid-fanout-step1-phasebarrier-747
status: draft
---
PhaseBarrier::runPhase (src/engine/fluidkernel.cpp, #747 step 1) must claim units in a drain loop: a participant keeps nextUnit[ph].fetch_add until the counter reaches the part count W, runs each claimed unit, raises done[ph], and only then waits on done[ph] (SpinWaitBackoff, never a sleep). The design note's section 2 pseudocode (docs/notes/water-one-fanout-per-tick.md: one fetch_add per participant per phase, then wait) deadlocks under a capped pool: at JobSystem(1) with W = 4 the caller and the single worker each claim one unit and spin on done[ph] >= 4 while the two queued helpers - the only claimants left - can never run. The note's own section 3 argument needs the drain: residents exhaust nextUnit[ph], so every claimed unit has a resident executor and done[ph] reaches W without queued participants. Step 2's fused runner must copy the drain loop, not the pseudocode line. Pinned by TEST(FluidKernel, PhaseBarrierCompletesWithOneWorker). Unknown until step 2 runs: the drain's cost when W far exceeds the worker count.

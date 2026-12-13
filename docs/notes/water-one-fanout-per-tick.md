# One fan-out per tick — CPU fluid passes design (#747)

Design only. Context: cpu-fluid-thread-scaling-747 ranks cause 1 as the tick's ~15 barriers starving behind the fluid job under a capped pool (7x at cap 8, 13x at cap 4); PR #4095 (bounded backoff, no sleep: SpinWaitBackoff, jobsystem.h:94-108) is merged on staging — this removes most of the barriers that backoff works around.

## 1. Barrier inventory (15 per tick)

One pool job per CPU tick (RunJob fluid.cpp:1598, submitted at -0.5, fluid.cpp:4281) calls CpuTick (called at fluid.cpp:1653, defined at fluid.cpp:3117), which dispatches to CpuTickPersistent when gCpuSlots (fluid.cpp:3118; default off, RAYLIBGAME_CPU_SLOTS, fluid.cpp:2797); both paths share the kernel fan-outs. A RunJob classify fan-out (ParallelParts at fluid.cpp:1625) also runs per tick before CpuTick; it is outside the 15 and this design leaves it alone. Each barrier is a ParallelParts (jobsystem.h:115-124): it submits parts-1 helper jobs (mutex + heap + cv.notify_one per job, jobsystem.cpp:49-60), the caller pulls parts from the shared counter, then waits on `done` with SpinWaitBackoff (jobsystem.h:123).

Inventory: pack bricks->g.a, fluid.cpp:3166 on the default CpuTick path (fluid.cpp:2983 on CpuTickPersistent); ParallelSlots is a ParallelParts wrapper, fluid.cpp:2877-2881; BeginTick parallel part (delta zero-fill slice, faceN zero + wet-mask seeding), fluidkernel.cpp:937 (part body 919-936); 3 substeps x {fall(0), plan(1), move-columns(3), apply(2)}, fluidkernel.cpp:977-980 -> RunPass fluidkernel.cpp:902/904 (12 barriers); unpack g.a->bricks, fluid.cpp:3215 on CpuTick (fluid.cpp:3039 on CpuTickPersistent). RunPass (fluidkernel.cpp:885-906) ping-pongs g.a/g.b (pass 0 reads a writes b; passes 1/2/3 read b write a, 886-887), strides slots (`for (i = part; i < n; i += parts)`, 893), parts = min(slots, CpuThreads()) (891) — a machine cap, not the pool worker count: under RAYLIBGAME_JOB_THREADS=4/8 helpers queue behind other pool work while the fluid worker spins.

Must stay serial: Substep's gon/gmask wet-group computation (fluidkernel.cpp:949-974, run on the calling thread); the persistent path's slot walk — release and cpuFree reuse (cpuOwners/cpuFree, fluid.cpp:2853/2855; release walks at fluid.cpp:2940 and 2957). BeginTick's delta zero-fill is NOT serial: it is sliced per part inside the BeginTick fan-out (fluidkernel.cpp:922, #747), so the fused version keeps it as slices.

## 2. Proposed structure: one fan-out per tick

The calling thread keeps every serial part; each substep's gon/gmask computation becomes a solo phase (one unit) inside the fan-out, and the delta zero-fill stays sliced across the units as today. One ParallelParts per tick replaces barriers 2-15; pack and unpack stay ParallelSlots for now, so 3 barriers per tick instead of 15 (folding them in later is optional).

New in fluidkernel.cpp (anonymous namespace + one entry point, e.g. RunTickFused):

- `struct PhaseBarrier`: per-phase `std::atomic<int> nextUnit, done` arrays plus the part count W. Claim loop per phase: `u = nextUnit[ph].fetch_add(1); if (u < W) { runUnit(ph, u); done[ph].fetch_add(1); }` then wait with SpinWaitBackoff (jobsystem.h:94-108) until `done[ph] >= W`. Release/acquire on done; no sleep; phase-indexed counters avoid reset races.
- Unit (ph, u) runs phase ph on slots list[u], list[u+W], ... — the same strided work set as today's ParallelParts part u (fluidkernel.cpp:893), so per-unit cell order is unchanged.
- Solo phases: the claiming worker runs them; the others spin on done (safe: the claimer is resident).
- The phase list is built per tick: move-columns only when p.columns && !quarter (fluidkernel.cpp:979).
- gPassTiming recorded per parallel phase; SetPassTiming/PassTimingMs (fluidkernel.cpp:910-911) unchanged.
- A/B flag RAYLIBGAME_FLUID_ONEFANOUT=1 (getenv pattern, cf. fluidkernel.cpp:948/976), default off; the old RunPass/Substep path stays untouched.

## 3. Deadlock when workers < slices, and why claiming avoids it

Pinned slices deadlock under a capped pool: part w spins waiting for part w', while w' is queued behind a busy worker (W = min(slots, CpuThreads()) can exceed the pool worker count under RAYLIBGAME_JOB_THREADS); the spinner holds a worker, so w' never runs. Today's ParallelParts already lets the caller pull every part from the shared counter (jobsystem.h:115-124), so a caller never waits on a helper that is merely queued; the #1671 fallback covers the busy-worker and clearQueued cases. The hazard is only the pinned-slice variant, which this design does not use.

The claim loop cannot deadlock:

- A worker waits only on done[ph], which rises only when a claimed unit completes; units are claimed from inside a running part body, so every claimed unit has a resident executor, and unit bodies never block on anything outside the pool (cell() is pure computation plus commutative atomics; no submits, no I/O).
- If nextUnit[ph] is exhausted, every unit is claimed, so residents finish them and done[ph] reaches W.
- A helper that was not scheduled starts late: it claims units of the current phase or finds phases done and moves on; its part still returns and increments ParallelParts' `done`.
- A helper dropped by clearQueued: its units are claimed by residents — the same outcome as today's caller-runs-everything fallback.

Standing rule: unit bodies of fused phases stay non-blocking (never wait on pool work).

## 4. Determinism

Fix A changes the thread-to-slice mapping and the barrier count, not the dependency graph:

- Phase order is identical: BeginTick-parallel, then per substep fall -> plan -> [move] -> apply, with the serial sections (the gon/gmask block, fluidkernel.cpp:949-974) between the same phases as today.
- Within a phase, slices already run concurrently today (ParallelParts parts run in parallel), so any cross-slice effect inside a pass is already order-independent. The effects are: (a) cross-slot delta updates — atomic fetch_add/sub (fluidkernel.cpp:613-614, 715-716), commutative integers, order-free; (b) every other cross-slot read (neighbour()'s inC/processed, faceN, gon) reads previous-phase data, fenced by the phase barrier.
- Within a unit, cell order is unchanged.

Any interleaving therefore yields bit-identical results — the same argument that makes today's factory sim deterministic (integer math, fixed order). Gates: the existing determinism memcmp tests (fluidkernel.cpp:1491, 1532) pass with the flag on under RAYLIBGAME_JOB_THREADS=1/2/4, and the step-1 test asserts every unit runs exactly once in phase order.

Not needed, so no escalation trigger fires: no lockstep-order change, no JobSystem public API change (ParallelParts and the existing threadCount() suffice).

## 5. Steps (three small build envelopes)

1. fluidkernel.cpp: PhaseBarrier + claim loop with a pinned test named FluidKernel.PhaseBarrierCompletesWithOneWorker: JobSystem js(1); ParallelParts with W=4 parts whose bodies run 3 phases x 4 units through the barrier, recording (phase, unit) pairs; assert all 12 ran exactly once, phases monotonic, done within 5 s. must_fail_on_base=true. ~90 lines.
2. fluidkernel.cpp: the fused runner behind RAYLIBGAME_FLUID_ONEFANOUT: one ParallelParts fan-out over phases [BeginTick-parallel (zero-fill slices included), then per substep: solo gon, fall, plan, (move), apply]; gPassTiming per parallel phase; old path untouched. ~150 lines.
3. fluid.cpp: wire CpuTickPersistent (fluid.cpp:2883) and CpuTick to the fused runner when the flag is on (pack/unpack stay ParallelSlots); run the measurement below; flipping the default is a follow-up PR only if the numbers and the determinism gates hold. ~40 lines.

## 6. Measurement

-O3 build. For each cap — RAYLIBGAME_JOB_THREADS unset, =8, =4 — run with and without RAYLIBGAME_FLUID_ONEFANOUT=1: `--test-fluid-load 40` (ms/tick, p95 frame time) and `--bench-fluid-cpu-dam` (sim wall time). Expectation: barriers per tick 15 -> 3; the overhead at caps shrinks toward the unset baseline, because a spinning worker no longer waits behind queued helpers. Determinism gate: sim output bit-identical with the flag on and off (same seed, same tick count), and the determinism tests above pass at caps 1/2/4.

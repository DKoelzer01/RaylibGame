# One fan-out per tick — CPU fluid passes design (#747)

Design only. Context: cpu-fluid-thread-scaling-747 ranks cause 1 as the tick's ~15 barriers starving behind the fluid job under a capped pool (7x at cap 8, 13x at cap 4); PR #4095 (bounded backoff, no sleep) is in review — this removes most of the barriers that backoff works around.

## 1. Barrier inventory (15 per tick)

One pool job per CPU tick (RunJob fluid.cpp:1598, submitted at -0.5, fluid.cpp:4281) calls CpuTick (fluid.cpp:1653), which dispatches to CpuTickPersistent when gCpuSlots (fluid.cpp:3118; default off, RAYLIBGAME_CPU_SLOTS, fluid.cpp:2797); both paths share the kernel fan-outs. Each barrier is a ParallelParts (jobsystem.h:81-90): it submits parts-1 helper jobs (mutex + heap + cv.notify_one per job, jobsystem.cpp:49-60), then the caller yield-spins on `done`.

Inventory: pack bricks->g.a, fluid.cpp:2983 (ParallelSlots is a ParallelParts wrapper, fluid.cpp:2877-2881); BeginTick parallel part (faceN zero + wet-mask seeding), fluidkernel.cpp:935; 3 substeps x {fall(0), plan(1), move-columns(3), apply(2)}, fluidkernel.cpp:975-978 -> RunPass fluidkernel.cpp:902/904 (12 barriers); unpack g.a->bricks, fluid.cpp:3039. RunPass (fluidkernel.cpp:885-906) ping-pongs g.a/g.b (pass 0 reads a writes b; passes 1/2/3 read b write a, 886-887), strides slots (`for (i = part; i < n; i += parts)`, 893), parts = min(slots, CpuThreads()) (891) — a machine cap, not the pool worker count: under RAYLIBGAME_JOB_THREADS=4/8 helpers queue behind other pool work while the fluid worker spins.

Must stay serial: BeginTick's delta zero-fill (fluidkernel.cpp:916); Substep's gon/gmask wet-group computation (fluidkernel.cpp:946-972); the persistent path's slot walk — release and cpuFree reuse (cpuOwners/cpuFree, fluid.cpp:2853/2855; walk fluid.cpp:2886-2960).

## 2. Proposed structure: one fan-out per tick

The calling thread keeps every serial part; the delta zero-fill and each substep's gon/gmask computation become solo phases (one unit) inside the fan-out. One ParallelParts per tick replaces barriers 2-15; pack and unpack stay ParallelSlots for now, so 3 barriers per tick instead of 15 (folding them in later is optional).

New in fluidkernel.cpp (anonymous namespace + one entry point, e.g. RunTickFused):

- `struct PhaseBarrier`: per-phase `std::atomic<int> nextUnit, done` arrays plus the part count W. Claim loop per phase: `u = nextUnit[ph].fetch_add(1); if (u < W) { runUnit(ph, u); done[ph].fetch_add(1); }` then `while (done[ph].load() < W) yield;`. Release/acquire on done; no sleep; phase-indexed counters avoid reset races.
- Unit (ph, u) runs phase ph on slots list[u], list[u+W], ... — the same strided work set as today's ParallelParts part u (fluidkernel.cpp:893), so per-unit cell order is unchanged.
- Solo phases: the claiming worker runs them; the others spin on done (safe: the claimer is resident).
- The phase list is built per tick: move-columns only when p.columns && !quarter (fluidkernel.cpp:977).
- gPassTiming recorded per parallel phase; SetPassTiming/PassTimingMs (fluidkernel.cpp:910-911) unchanged.
- A/B flag RAYLIBGAME_FLUID_ONEFANOUT=1 (EnvFlag pattern, cf. fluidkernel.cpp:946/973), default off; the old RunPass/Substep path stays untouched.

## 3. Deadlock when workers < slices, and why claiming avoids it

Pinned slices deadlock under a capped pool: part w spins waiting for part w', while w' is queued behind a busy worker (W = min(slots, CpuThreads()) can exceed the pool worker count under RAYLIBGAME_JOB_THREADS); the spinner holds a worker, so w' never runs. The #1671 fallback only covers helpers that clearQueued dropped before they started, not helpers merely queued.

The claim loop cannot deadlock:

- A worker waits only on done[ph], which rises only when a claimed unit completes; units are claimed from inside a running part body, so every claimed unit has a resident executor, and unit bodies never block on anything outside the pool (cell() is pure computation plus commutative atomics; no submits, no I/O).
- If nextUnit[ph] is exhausted, every unit is claimed, so residents finish them and done[ph] reaches W.
- A helper that was not scheduled starts late: it claims units of the current phase or finds phases done and moves on; its part still returns and increments ParallelParts' `done`.
- A helper dropped by clearQueued: its units are claimed by residents — the same outcome as today's caller-runs-everything fallback.

Standing rule: unit bodies of fused phases stay non-blocking (never wait on pool work).

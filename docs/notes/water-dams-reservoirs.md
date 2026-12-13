# Water: dams and reservoirs - what the CPU fluid sim needs (#3981)

Citations: staging @ 0240a614 (fluid.cpp = src/engine/fluid.cpp); line numbers spot-checked against that tree.

## 1. Holding a large still reservoir cheaply

Grid: cell 0.25 m (CellSize, waterfield.cpp:27-30), brick = 16^3 cells = 4 m (B, fluid.cpp:49; kBrick, waterfield.h:24). A 200x200x10 m lake = 800x800x40 cells = 50x50x2.5 bricks, ~7,500 (depth rounds to 3 layers). MaxBricks() = 32,768/site (fluid.cpp:144); site reach 256 m (fluid.cpp:58): one site holds the lake only if all of it is within reach.

Still water sleeps on CPU, does not steady: a brick settles when drift <= kSettleDiff over kSettleSteps=180 windows (3 s) and net column current < kSteadyNet=5 cm/s (fluid.cpp:116-122,241,1748-1758); settled bricks leave the tick list (active=false, fluid.cpp:1752) until Touch (fluid.cpp:733). A brick with a net current never settles (`!flowing`, fluid.cpp:1750); outside lockstep it turns `steady` instead (#674, fluid.cpp:1748), and under lockstep it does neither (`!lockstep`), so a lockstep lake with a through-flow keeps every brick awake. Freezing a flat brick while keeping its flow rates (sleep by flatness) is not built; #674 only covers the steady flag.

Skip paths, both off by default: quiet-brick RAYLIBGAME_CPU_LOD (#3650,#3756; fluid.cpp:2757-2763: unchanged, idle >= 40, no changed neighbours) and far RAYLIBGAME_CPU_FAR (#3757; fluid.cpp:2769; kFarMetres=96 GUESS fluid.cpp:2770; every 4th tick via cpuFarAge, fluid.cpp:179,2841). Skipped bricks keep their slot, idle ages. Both measure from the foci the host supplies via Fluid::SetFocusSource (fluid.cpp:3935; gCpuFoci) - machine-dependent; the hash-trace scenario forces both flags to 0 (tests/scenarios/water_hash_trace.cpp:39). Whether lockstep itself leaves the focus unset is unverified.

Cost: tick = 25 ms (kTickSeconds, fluid.cpp:79). The ~0.255 ms per awake brick (-O3) is the envelope's figure (no such constant in code), matching #3757's bench (PR #3826): lake 0.755 ms/tick at ~3.4 awake (~0.22 ms/brick). 25 ms / 0.255 ms ~= 100 awake bricks: a 7,500-brick lake must settle off the tick list (or far-skip) to fit. Levelling pace also scales with awake count (fluid.cpp:126-129).

## 2. Spillway and gate -> sim cells

Part cells are visible to the sim: each plot's solid cells are copied into an immutable PlotSnap/PartSolid on plot-version change (fluid.cpp:310-358,3543-3545,3580). Classify marks a cell kSolid when PartSolid::solidAt finds a solid part cell at the centre or any of 6 probes at +-0.35 m (fluid.cpp:576,328-345; #391,#694); part tops feed the cell's shut ground share (fluid.cpp:615; #1772). A wall holds water; a hole in it is open.

No gate or spillway part or toggle exists (grep turbine/spillway/sluice over src/ -> only wind.h:4). A runtime open/close is part add/remove: the version bump diffs the snapshot into 2 m terrain-edit buckets (fluid.cpp:3543-3545,3574); ApplyCommand kind 0 (fluid.cpp:1158-1180) reclassifies bricks in place (ready=false, keepFill, fluid.cpp:1178) or EnsureAround(reclassify=true) (fluid.cpp:1069,1169), starting a site in water; solid added into a river releases the reach (#361). Wake: Touch (fluid.cpp:733) plus a count-based reclassification queue, 4/step big, 24/step small (fluid.cpp:130-140; #3618,#3635): a ~1350-brick dam edit takes many ticks.

Overflow level: nothing sets it; it emerges - water rises to the lowest crest and flows over through ordinary column flow. Only kSource|kStatic cells hold a level (pinned to a target, fluid.cpp:668; exact semantics unverified).

## 3. What a turbine can read

Fluid::FlowAt(body, local, radius) (fluid.cpp:3413; fluid.h:82-86): flow through the water around a body-local point, Vector3 length in m^3/s (#392; CPU readout PR #3963); radius clamped >= 0.5 m (fluid.cpp:3416).

CpuFlowResolve (fluid.cpp:2241-2272) maps a watch to cells within the radius sphere, weighting axis fluxes by chord weight 1/(2*sqrt(r^2-d^2)+1) (fluid.cpp:2264). CpuFlowRead (fluid.cpp:2276-2290) converts fill units/dispatch to m^3/s via CellVolume()/(255*kTickSeconds*speed*gTickMul) (fluid.cpp:2278), sums weighted fluxes x0.5 (disc flux, W4c), EMA lerp 0.1 (fluid.cpp:2287).

Rate: once per CPU tick (25 ms). First call at a new position returns {0,0,0}; a watch expires 3 s after its last query (fluid.cpp:3420,2247). No turbine part exists in src/ today.

## 4. A filling reservoir under lockstep (#333)

RAYLIBGAME_FLUID_LOCKSTEP: a tick is floor((SimTime()-gLockstepOrigin)/kTickSeconds) - the sim clock, not frame accumulation (#814; fluid.cpp:3847-3855).

Inputs are not tick-stamped: Command = {kind, body, centre, radius, m3, fluid, head, seq} (fluid.cpp:386; 0 edit, 1 take, 2 pour, 3 source) - no tick field; commands are taken as the tick's job launches and applied by that job (fluid.cpp:430,1311; #814). Determinism = SimTime grid + identical arrival; only take carries a seq (#1677; fluid.cpp:387-392).

Fluid::StateHash (fluid.cpp:4280-4317; #333 lockstep step 1): FNV-1a over sites sorted (body,index), bricks sorted by key; per brick: key, per-cell fill/flags/target/shut, ready, keepFill, displace, basin, reach, active, settled, idle, cpuFarAge, checkStep, sinkRelease, blockRelease, blocked, cpuMask, check, lost, carry, press, faces. Not hashed (fluid.cpp:4280-4285): GPU slots, publish/draw state, stats, levelling marks, soil, column records; springs/releases out of step-1 scope. PR #3976: -O1 traces identical; -O3/MSVC, ARM, moving focus uncovered (#333). Ruling 2026-12-12 (#333): GPU water sim dropped; lockstep CPU-only.

Gate-open mid-fill risk: opening = part removal -> version bump -> edit command -> reclassification flipping flags (kSolid), and flags are hashed - machines applying the removal on different ticks, or with different focus-driven skips, diverge. Mitigations: the hash-trace scenario forces LOD/FAR off; pace is count-based so readiness is machine-independent (fluid.cpp:130-134). Gaps: no tick stamp (arrival skew shifts the reclassification by a tick); the 4/step drain makes the exact open tick depend on the backlog at arrival.

# Fluid sim env switches (#333)

Every env switch read in src/engine/fluid.cpp, src/engine/fluidkernel.cpp and src/engine/fluidkernel.h - 59 distinct names - is listed
below and classified by whether it changes the fluid sim result. A client whose env differs from the host's on a
"yes" row desyncs silently under lockstep, because no handshake compares the two. RAYLIBGAME_FLUID_LOCKSTEP
forces the deterministic path (ticks on the simulation's clock, synchronous readback, one order for CPU and GPU).
Step 2 (#333) gates the switches marked yes below: lockstep pins RAYLIBGAME_STEADY_NET to its 5.0 cm/s default and RAYLIBGAME_STEADY_SNAPSHOT off, and the focus set is sorted by (body, x, y, z) before use.
Step 2b (ruling D6) re-enables RAYLIBGAME_CPU_FAR and RAYLIBGAME_CPU_LOD under lockstep: their skips read only the shared foci (the focus source), quantised to the 0.25 m kFocusQuantumMetres lattice and then sorted, so every peer makes the same skip decision on the same sim step (water.gotcha-cpu-focus-lockstep). RAYLIBGAME_LOCKSTEP_SHARED_SKIPS=0 restores the step-2 safe path that forces both skips off.
The in-code allowlist is Fluid_SimSwitches() in src/engine/fluid.cpp, and the FluidSimSwitchAudit unit test keeps
this table current: a new unlisted read in any of the three files fails it.

| name | default | what it changes | affects sim result | gated by lockstep |
| --- | --- | --- | --- | --- |
| FLUID_ADVECT_Q | off | the pair target blends the giver's discharge (A/B) | yes | no |
| FLUID_CARRY | on | a column pair keeps its sub-unit carry instead of dropping it (#2762) | yes | no |
| FLUID_COLUMNS | on | the column-pair flow model, CPU and GPU | yes | no |
| FLUID_COL_QUARTER | off | the old per-pair quarter of a run's give/take limit (A/B) | yes | no |
| FLUID_CPU | off | the CPU kernel instead of the GPU's | no | no |
| FLUID_CPU_FULLFIRST | off | the tick's first CPU substep runs every cell (A/B) | no | no |
| FLUID_DAMP | on (12 /s) | extra linear friction on a column pair not driven or running against its head difference (#3437) | yes | no |
| FLUID_NOADVECT | on | the GPU step's advection pass | yes | no |
| RAYLIBGAME_BENCH_DAM_OUTLETS | 6 | the dam bench scene's outlet holes, clamped 1..6 (#747) | no | no |
| RAYLIBGAME_BENCH_FOCUS_OFFSET | 0.0 | metres of the bench basin's focus offset | no | no |
| RAYLIBGAME_BENCH_SCENE | (unset) | which scene the CPU bench runs: "dam" the dam-break scene, "asleep" / "asleep-still" the 324-brick lake born asleep (with / without a ripple), unset or any other value BenchScene (#747) | no | no |
| RAYLIBGAME_CPU_FAR | off | far bricks step every fourth tick (off, #3757) | yes | yes, off only when RAYLIBGAME_LOCKSTEP_SHARED_SKIPS=0 |
| RAYLIBGAME_CPU_LOD | off | skips quiet bricks from the tick's list (#3650) | yes | yes, off only when RAYLIBGAME_LOCKSTEP_SHARED_SKIPS=0 |
| RAYLIBGAME_CPU_SLOTS | off | persistent CPU slots, #3651; off until the A/B | no | no |
| RAYLIBGAME_FILM_EVAP | on | films below 2 cm evaporate on the evap schedule, CPU kernel, #3681 | yes | no |
| RAYLIBGAME_FILM_HOLD | 300 steps | how long a brick's films stay drawn after moving | no | no |
| RAYLIBGAME_GEN_ORIGINAL_GROUND | on | generated water judged over the original ground (#1520) | yes | no |
| RAYLIBGAME_LOAD_PROFILE | off | prints how long a load waited for the running step | no | no |
| RAYLIBGAME_LOCKSTEP_SHARED_SKIPS | on | lockstep runs CPU far-skip and LOD on the quantised, sorted shared foci; =0 forces both off (#4002 safe path) | yes | no |
| RAYLIBGAME_RIVERFLOW_LOG | off | diagnostics: each reach's measure once a second | no | no |
| RAYLIBGAME_RIVERFLOW_WALL | off | the old per-wall-second outflow measure (A/B) | no | no |
| RAYLIBGAME_SOAK | off | soil sampling and film drying, #3681 | yes | no |
| RAYLIBGAME_STEADY_NET | 5.0 (cm/s) | a held-level brick's net current counting as flow | yes | yes |
| RAYLIBGAME_STEADY_SNAPSHOT | off | the last readback alone decides steady flow (A/B) | yes | yes |
| RAYLIBGAME_WATER_HF | off | the water surface's height-field tiles | no | no |
| RAYLIBGAME_WATER_HF_BLEND | off | blends the surface between two syncs | no | no |
| RAYLIBGAME_WATER_HF_CHECK | off | compares the tile buffer's records with the C++ ones | no | yes |
| RAYLIBGAME_WATER_HF_DRAW | off | draws the height-field surface | no | no |
| RAYLIBGAME_WATER_HF_HANDOVER | off | a column's records redraw where a tile changed hands | no | no |
| RAYLIBGAME_WATER_SHUT | on | a partly solid cell keeps its ground share (#454) | yes | no |
| VOLDBG | off | prints the cells it summed, per query | no | no |
| RAYLIBGAME_FLUID_AWAKE_SKIP | off | the persistent CPU tick's pass 1 merges its two full brick scans into one while RAYLIBGAME_CPU_LOD and RAYLIBGAME_CPU_FAR are both off (#747) (A/B, bit-identical) | no | no |
| RAYLIBGAME_FLUID_CENSUS | off | prints a read-only census of the CPU tick (brick classes, active cells, wake reasons, per-pass busy vs wall; #747) | no | no |
| RAYLIBGAME_FLUID_DEBUG | off | the debug view's per-cell colouring | no | no |
| RAYLIBGAME_FLUID_DIAG | off | reports what holds leftover water; off (#3895) | no | no |
| RAYLIBGAME_FLUID_APPLY_FAST | on | the apply pass's early-outs and hoists (A/B; =0 restores the old pass-2 path, #747) | no | no |
| RAYLIBGAME_FLUID_FALL_VEC | off | branch-free downFlux in the fall pass (perf path; same integer arithmetic, bit-identity claimed and tested: FluidKernel.FallVecDownFluxExhaustive, FluidFallVec.LakeWithPourHashesTheSameOffAndOn; #747) | no | no |
| RAYLIBGAME_FLUID_FLAG_FIXUP | off | the apply pass defers its flag and wet-mask writes to one per-slot flush (A/B, bit-identical, #747) | no | no |
| RAYLIBGAME_FLUID_FLATSLEEP | on | a brick whose water surface stays flat to within 5 cm for 120 sim steps sleeps (#2762) | yes | no |
| RAYLIBGAME_FLUID_FLOW_SPLIT | off | splits flowing from changed (#747): a non-zero planned column flow sets flag bit 7 instead of bit 0; the CPU readback wakes neighbours only on changed or on the flowing start/stop edge, not every flowing tick. ON may change results. | yes | no |
| RAYLIBGAME_FLUID_GSCALE | 0 (unset) | forces the kernels' gravity scale on every body | yes | no |
| RAYLIBGAME_FLUID_GROUPS | on | the dry-cell group skip, CPU and GPU (#747) | no | no |
| RAYLIBGAME_FLUID_INIT | 0 (unset) | forces the bricks classified a step | yes | no |
| RAYLIBGAME_FLUID_KEEP_SLOTS | off | every brick keeps its slot (before #675) | no | no |
| RAYLIBGAME_FLUID_LEVEL | on | runs the levelling pass; =0 skips it (A/B) | yes | no |
| RAYLIBGAME_FLUID_LOCKSTEP | off | the deterministic path: one clock, one order | yes | it is the gate |
| RAYLIBGAME_FLUID_NOEVAP | off | keeps evaporation and drying off (tests) | yes | no |
| RAYLIBGAME_FLUID_ONEFANOUT | off | will fold a CPU tick's ParallelParts barriers into one fan-out per 4 substeps via PhaseBarrier (#747 step 2, A/B). Not read anywhere yet: FluidKernel::TickFused exists but CpuTick does not call it; step 3 wires it | no | no |
| RAYLIBGAME_FLUID_PRESSURE | on | the pressure pass: full cells carry the free surface's head (#1168); =0 for the fluid/u-bend-off baselines | yes | no |
| RAYLIBGAME_FLUID_REALFLOW | on | the drawn current comes from the solver | no | no |
| RAYLIBGAME_FLUID_SHARE_INT | off | the old integer levelling share, for A/B (#1041) | yes | no |
| RAYLIBGAME_FLUID_RING_TRIM | on | the CPU tick's ring skips bricks that provably cannot matter (#747) (A/B) | no | no |
| RAYLIBGAME_FLUID_SITE_BRICKS | 16 | bricks a site spans; shrinks it (#384) | yes | no |
| RAYLIBGAME_FLUID_SUBSTEP_SCALE | 0 (unset) | forces the substeps a cell size takes (A/B) | yes | no |
| RAYLIBGAME_FLUID_SYNC_READBACK | off | downloads each dispatch back synchronously | no | yes |
| RAYLIBGAME_FLUID_TRACE | off | prints a per-tick brick hash in lockstep (#968) | no | yes |
| RAYLIBGAME_FLUID_TRACE_BRICKS | off | prints every traced tick's per-brick hashes | no | no |
| RAYLIBGAME_FLUID_TRACE_CELLS | none | prints one brick's traced cells, x,y,z | no | no |
| RAYLIBGAME_FLUID_TRACE_FILE | none | the file the traced ticks are written to | no | no |
| RAYLIBGAME_FLUID_TRACE_STOP | 0 | traced ticks after which the run ends | no | no |

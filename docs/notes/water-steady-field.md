# Steady water as a flux field (design note, #674)

Idea (user, 2026-12-12): once flow is mostly steady, a whole brick can collapse to an inflow/outflow number plus a vector. Water becomes a 3D vector field: each brick stores how much water moves through it and which way; full cell simulation runs only where something changes - the origin of a change, the bricks just upstream, the cascade downstream, the free surface, boundaries where flow deviates from steady. GPU fluid sim is dropped (user decision 2026-12-12); CPU only.

## 1. What exists today

- Steady freeze (#674, PR #3978). A brick whose levels hold over a settle window while water keeps moving through turns `steady` (`Brick::steady`, fluid.cpp): net current at least 5 cm/s (`kSteadyNet`, RAYLIBGAME_STEADY_NET), volume held, drift within tolerance. It never sleeps and keeps running; readback and publish thin to once every 40 ticks (`kSteadySampleTicks`). Its face flow rates (`faces`/`carry`) are stored, so frozen and awake behave the same. PR #3978 extended steady to CPU bricks (guard: `!lockstep`; steady bricks are no longer GPU-only); lockstep pins the gate to the default.
- Flat sleep (#4007). Surface flat to within 5 cm (`kFlatDiff`) for 120 sim steps sleeps the brick (RAYLIBGAME_FLUID_FLATSLEEP, `Brick::flatSince`, hashed in StateHash); streams and drains keep running.
- Height-surface render store (`waterhf.cpp`, RAYLIBGAME_WATER_HF): per-column surface records (`Brick::rec`) that draw open water; it is a render store, not a sim. The sim hybrid `RAYLIBGAME_FLUID_HF` (decisions.md, #3650) is only a plan and is not on staging, so step 3 below is a new build.
- CPU dry-cell skip (RAYLIBGAME_FLUID_GROUPS, #747): kernels step only the 64-cell groups (16x4x1) near water; bit-identical to the full pass.
- LOD and far skip (#3650 / #3757). RAYLIBGAME_CPU_LOD skips quiet bricks (idle at least 40 steps, no changed neighbour); RAYLIBGAME_CPU_FAR skips bricks far from the player. Skipped bricks keep slot and cells; spill wake flags make it self-healing.

## 2. The brick state ladder

| Rung | Stores | Runs per tick | Status |
|---|---|---|---|
| Full cells | every cell's fill, flags, targets | all substeps | today |
| Steady, frozen | last published cells + stored face flow rates | keeps running; publish thinned to 1 tick in 40 | today (#674) |
| Flux summary | mean flow vector, in/out totals per face, surface-cell list (height + per-column flow) | nothing; answers readers from stored numbers | proposed |

Promote from steady when the flow vector has held for a set number of sim steps (a count, like kFlatSleepSteps) and no wake flag arrived. Demote on: a terrain or part edit, a source/sink rate change, a blocking or displacing object, a moving neighbour, the surface straying past the flat tolerance, a boundary flux mismatch.

## 3. What readers need

- FlowAt (fluid.cpp) and its watches - wheel torque (rotationsources.cpp), water-cave audio, the flow readout, the CPU flux readout (#3650): each reads a flow vector (m^3/s) around a point. A summary brick answers from its mean vector scaled by the wetted face area - same units, readers unchanged.
- Water shader: draws per-column current from colFlow/drawnFlow (#677); the summary must keep per-column flow with the surface list, else a mean-only brick draws still water in a moving stream - the reader most at risk.
- Intakes and sinks (boiler, irrigation): the per-face totals answer the flow into their cell.
- Floating objects: need the surface height under them; the surface-cell list gives it, and a displacing object demotes the brick.
- Lockstep StateHash (Fluid::StateHash): hashes brick state (flatSince already, #4007); summary fields must be hashed too, and promotion/demotion must be pure sim-step counts, so all machines promote on the same tick.

## 4. Conservation

A summary brick collapses its inside faces: mean vector and per-face totals must balance; promotion checks in equals out plus any volume change. At a boundary with an awake neighbour the shared face's flux is held as stored (#674's plan); the kernel already treats a skipped brick as sleeping with wake flags, so a summary brick is the same rule with numbers stored. Volume drift past the settle tolerance demotes.

## 5. Determinism and lockstep

- Promotion and demotion use sim-step counts and fixed orders, never wall time (the init pace's rule, #3618).
- Env switches are pinned in lockstep (kSteadyNet reads the default when lockstep is on, #333): the rule must behave identically on both sides of the handshake.
- The hash-trace scenario prints Fluid::StateHash every 40 sim steps; summary fields go into that hash, so promotion jitter shows as mismatches first.
- The far-skip epic makes distance skipping shared and deterministic; summary bricks must not change the far-skip set, and far-skipped bricks must not promote.

## 6. Staged plan and when to stop

- Step 0 - measurement (gating). The census job cpu-fluid-census-747 must report on play scenes (dam reach, river, ponds, player channels): the fraction of wet bricks reaching steady or flat sleep, the share of the fluid tick their substeps cost, and which readers change output when a brick is frozen. Nothing below starts without it.
- Step 1 - store the summary (S): per-face totals and the mean vector on steady bricks; data only, hashed; no behaviour change.
- Step 2 - readers from the summary (M): FlowAt, intakes and the shader read stored rates on steady bricks; the #674 awake-vs-frozen parity check is the gate.
- Step 3 - surface-only open water (L): the surface-cell list replaces full cells for steady open water; a new build; it needs the height-surface sim hybrid (#3650), which is not on staging, and is gated on the census deep-calm share >= ~25 % (see water-tree-velocity.md stage B).
- Step 4 - full skip (XL, riskiest last): steady summary bricks leave the tick entirely, boundary flux held.

Kill criteria - stop if: the census finds few steady bricks in play scenes; a reader cannot be made to match (shader flow, wheel torque drift); lockstep hashes mismatch from promotion differences; held boundary flux forces bricks back to full simulation every tick.

# Steady water as a flux field (design note, #674)

**Status (user ruling, 2026-12-13, decisions.md "Water: CPU fluid speed direction after the system review"; review `Z:\claude-media\notes\water\2026-12-13-fluid-system-review.md` section 6 Q1).** The steady-skip design is the flux-holding freeze in section 0. The mean-vector summary rung and the surface-only and full-skip steps (sections 2-4, steps 1-4 of section 6) are NOT ADOPTED (user, 2026-12-13): the user does not want a layered pools/columns/cells model. Step 0 (measurement) still gates the freeze. `water-tree-velocity.md` is NOT ADOPTED.

Idea (user, 2026-12-12): once flow is mostly steady, a whole brick can collapse to an inflow/outflow number plus a vector. Water becomes a 3D vector field: each brick stores how much water moves through it and which way; full cell simulation runs only where something changes - the origin of a change, the bricks just upstream, the cascade downstream, the free surface, boundaries where flow deviates from steady. GPU fluid sim is dropped (user decision 2026-12-12); CPU only.

## 0. Ruled design: a flux-holding freeze (user, 2026-12-13)

- **Split "flowing" from "changed" first.** `flowing` is the net-current test (fluid.cpp:1822-1828); `changed` is the readback and publish flag. The freeze keys on flow. A freeze on unchanged fill never fires on flowing water, which is why the ruling replaces it. The per-cell flow planning is at fluidkernel.cpp ~688-697 and the CPU tick's dry-cell pass at fluid.cpp ~3468-3478.
- **Freeze whole brick column stacks.** A frozen stack steps no cells. Each boundary face keeps its stored boundary flux (the flow the kernel last computed on that face), and the stored flux is what the neighbour sees.
- **Exact mass through an integer debt ledger.** Flux that a frozen boundary owes but has not applied is kept in integer fill units and paid back when the stack thaws. Nothing is stored as a fraction, so mass cannot drift at a boundary.
- **Lockstep-safe.** Freeze and thaw are pure sim-step counts in fixed order (never wall time). Frozen state, boundary fluxes and the ledger go into `Fluid::StateHash`.
- **Default-off switch.** The env name is a GUESS until the code lands; it is off in every build until the acceptance below passes.
- **Acceptance (from the ruling).** The column-interior skip stays bit-identical (the `DryCellSkipIsBitIdentical` pattern). An approximate freeze is acceptable only if mass stays exact, it saves at least 15 % of the fluid tick in the census scenes, and the drain curve stays within 5 % of the unfrozen sim.
- **Not part of this design:** the layered summary (sections 2-4) and a 4x4x4 cube tile level (`water-tree-velocity.md`). The review advises against both; they are recommendations, not rulings, and the user has ruled out the layered model.

## 1. What exists today

- Steady flag (#674, PR #3978 put it on CPU bricks too). A brick whose levels hold over a settle window while water keeps moving through turns `steady` (`Brick::steady`, set at fluid.cpp:1837 under `!lockstep`): net current at least 5 cm/s (`kSteadyNet`, RAYLIBGAME_STEADY_NET), volume held, drift within tolerance. It is NOT a freeze. The CPU kernels never read `steady` (fluidkernel.cpp), so a steady CPU brick runs every substep and republishes every tick. Only the GPU readback sampler (fluid.cpp ~2497-2534) reads it, thinning readback to one tick in `kSteadySampleTicks` (40). The flag feeds stats (`steadyBricks`), `SteadyAt` and the bench census. Lockstep pins the gate to its default.
- Flat sleep (#4007). Surface flat to within 5 cm (`kFlatDiff`) for 120 sim steps sleeps the brick (RAYLIBGAME_FLUID_FLATSLEEP, `Brick::flatSince`, hashed in StateHash); streams and drains keep running.
- Height-surface render store (`waterhf.cpp`, RAYLIBGAME_WATER_HF): per-column surface records (`Brick::rec`) that draw open water; it is a render store, not a sim. The sim hybrid `RAYLIBGAME_FLUID_HF` (decisions.md, #3650) is only a plan and is not on staging, so step 3 below is a new build.
- CPU dry-cell skip (RAYLIBGAME_FLUID_GROUPS, #747): kernels step only the 64-cell groups (16x4x1) near water; bit-identical to the full pass.
- LOD and far skip (#3650 / #3757). RAYLIBGAME_CPU_LOD skips quiet bricks (idle at least 40 steps, no changed neighbour); RAYLIBGAME_CPU_FAR skips bricks far from the player. Skipped bricks keep slot and cells; spill wake flags make it self-healing.

## 2. The brick state ladder

| Rung | Stores | Runs per tick | Status |
|---|---|---|---|
| Full cells | every cell's fill, flags, targets | all substeps | today |
| Steady flag (today) | every cell, every substep; CPU publishes every tick | runs every substep; GPU readback thinned to 1 tick in 40 | today (#674): a flag, not a freeze |
| Flux-holding freeze (section 0) | a brick column stack: stored boundary fluxes and the integer debt ledger | no cell stepping inside the stack | ruled 2026-12-13; not built |
| Flux summary: mean vector, per-face totals, surface-cell list | - | - | NOT ADOPTED (user, 2026-12-13) |

**NOT ADOPTED (user, 2026-12-13): the promotion and demotion rules below are for the summary rung only.**
Promote from steady when the flow vector has held for a set number of sim steps (a count, like kFlatSleepSteps) and no wake flag arrived. Demote on: a terrain or part edit, a source/sink rate change, a blocking or displacing object, a moving neighbour, the surface straying past the flat tolerance, a boundary flux mismatch.

## 3. What readers need (summary rung: NOT ADOPTED; the freeze keeps the stored rates readers already use)

- FlowAt (fluid.cpp) and its watches - wheel torque (rotationsources.cpp), water-cave audio, the flow readout, the CPU flux readout (#3650): each reads a flow vector (m^3/s) around a point. A summary brick answers from its mean vector scaled by the wetted face area - same units, readers unchanged.
- Water shader: draws per-column current from colFlow/drawnFlow (#677); the summary must keep per-column flow with the surface list, else a mean-only brick draws still water in a moving stream - the reader most at risk.
- Intakes and sinks (boiler, irrigation): the per-face totals answer the flow into their cell.
- Floating objects: need the surface height under them; the surface-cell list gives it, and a displacing object demotes the brick.
- Lockstep StateHash (Fluid::StateHash): hashes brick state (flatSince already, #4007); summary fields must be hashed too, and promotion/demotion must be pure sim-step counts, so all machines promote on the same tick.

## 4. Conservation (summary rung: NOT ADOPTED; the freeze's rule is in section 0)

A summary brick collapses its inside faces: mean vector and per-face totals must balance; promotion checks in equals out plus any volume change. At a boundary with an awake neighbour the shared face's flux is held as stored (#674's plan); the kernel already treats a skipped brick as sleeping with wake flags, so a summary brick is the same rule with numbers stored. Volume drift past the settle tolerance demotes.

## 5. Determinism and lockstep

- Promotion and demotion use sim-step counts and fixed orders, never wall time (the init pace's rule, #3618).
- Env switches are pinned in lockstep (kSteadyNet reads the default when lockstep is on, #333): the rule must behave identically on both sides of the handshake.
- The hash-trace scenario prints Fluid::StateHash every 40 sim steps; summary fields go into that hash, so promotion jitter shows as mismatches first.
- The far-skip epic makes distance skipping shared and deterministic; summary bricks must not change the far-skip set, and far-skipped bricks must not promote.

## 6. Staged plan and when to stop

- Step 0 - measurement (gating). The census job cpu-fluid-census-747 must report on play scenes (dam reach, river, ponds, player channels): the fraction of wet bricks reaching steady or flat sleep, the share of the fluid tick their substeps cost, and which readers change output when a brick is frozen. Nothing in section 0 starts without it.
- Step 1 - store the summary (S): NOT ADOPTED (user, 2026-12-13). Stored boundary fluxes come in with section 0 instead.
- Step 2 - readers from the summary (M): NOT ADOPTED. Readers keep the stored rates the freeze already holds; the #674 awake-vs-frozen parity check stays the gate for the freeze.
- Step 3 - surface-only open water: NOT ADOPTED (user, 2026-12-13; a layered height-surface model).
- Step 4 - full skip of summary bricks: NOT ADOPTED. The freeze of section 0 is the replacement.

Kill criteria - stop if: the census finds few steady bricks in play scenes; a reader cannot be made to match (shader flow, wheel torque drift); lockstep hashes mismatch from promotion differences; held boundary flux forces bricks back to full simulation every tick.

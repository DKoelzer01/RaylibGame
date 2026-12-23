---
id: water.gotcha-column-stale-kind
title: Column flow left a dry cell its old kind and lava turned to rock (and what was ruled out)
kind: gotcha
area: water
topics: [fluids, kinds, lava, column-flow]
sources: [src/engine/fluidkernel.cpp:Pass::colApply, src/engine/fluidkernel.cpp:Pass::kindForColumn, src/engine/fluid.cpp:CrustLava, "#2291", "PR #2292"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluid.cpp]
confidence: doc-derived
supersedes: [water.deadend-lava-spread-limit]
verified: 2026-12-22 1d40db8b kb-factcheck-water1-3893
status: reviewed
---
Symptom (PR #2292 (column-pair water flow on by default)): lava scenarios lost their lava:
0.014 of 0.3 m^3 left after 12 s.

Cause: a dry cell filled through the column pass kept its **stale kind** (water, 0); only the face rules took
the kind from a side neighbour. The lava puddle grew a rim of water-kind films, and
`CrustLava` (lava beside water -> rock) ate it.

Ruled out first (#2291 comments, 2026-11-30): the column pass ignoring the per-kind spread limit, plus evaporation.
Changing lava's viscosity and spread limit, and `RAYLIBGAME_FLUID_NOEVAP=1`, did not help; with the crust rule off
0.298 m^3 stayed.

Fix in place: a dry cell that takes water in the column apply gets the kind of an overflow from below if that
differs from its old kind, else `Pass::kindForColumn` (the fullest side neighbour at its own row, else the row below,
else above). CPU only: the GPU twin was removed (#4907). `CrustLava` needs water of at least `kindMinSpread[0]`.
Guard: `FluidKernel.ViscousKindKeepsItsVolumeUnderColumnFlow`.

What to do: a kernel path filling an empty cell sets its kind from the giver. For "fluid disappears", separate
the removers first: kernel evaporation, host drying, `CrustLava`.

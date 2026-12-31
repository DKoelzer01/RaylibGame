---
id: water.subsystem-dry-cell-groups
title: "The dry-cell group skip: 64-cell groups, gmask/gon masks (#747/#675; the fluid_groups.comp twin was deleted, #4907)"
kind: subsystem
area: water
topics: [fluids, cpu-tick, gpu, dry-cell, switches]
sources: [src/engine/fluidkernel.h:Grid, src/engine/fluidkernel.cpp:RunPass, src/engine/fluid.cpp:Brick, src/engine/fluidkernel.cpp:colPair, src/engine/fluidkernel.cpp:runUp, "#747", "#675"]
paths: [src/engine/fluidkernel.h, src/engine/fluidkernel.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1d40db8b kb-factcheck-3893
status: draft
---
The CPU kernel skips dry 64-cell groups - once the twin of a GPU `fluid_groups.comp` (deleted with the GPU sim, #4907; the CPU skip is #747). A "where does the tick cost go" census must count cells by group and skip state, not only by brick.
- Each 16x16x16 brick splits into 64 groups of 64 cells shaped 16x4x1 (group index = local >> 6; the `Grid` comment writes it as z * 4 + y / 4): four y-groups per z layer, 16 z layers.
- Per slot `Grid::gon` is a 64-bit "run this group" mask; `Grid::gmask` holds the wet-group masks of a ring of three substeps (6 uint32 words; index slot * 6 + substep * 2 + word), and `Substep` runs a group that was wet in either of the last two substeps or borders one. `BeginTick` seeds the first substep's masks from the packed cell words; across each face, `Substep` widens the set with the neighbouring brick's wet groups, so wetting relays across bricks. `RunPass` visits only the groups `gon` sets (an all-ones `gon` runs the whole brick).
- `Brick::cpuMask[4]` carries each brick's group state between ticks; the CPU pack/unpack glue relays it into and out of `gmask` (`water.contract-brick-kernel-state`).
- `RAYLIBGAME_FLUID_GROUPS=0` disables the skip; `FLUID_CPU_FULLFIRST=1` runs every cell in the first substep of every tick (both names are in the audit's `kNonSim` list; `water.contract-fluid-sim-switches`).
- Why the skip is bit-identical (#747): every `colPair` write target outside its own group is a target of a wet cell's pair, and each class lands in the wet+dilated `gon` set: run tops (`giverTop`) are wet cells of the run (`runUp` walks up to 64 rows up the column, crossing bricks via `stepZ`); heads sit one row above a wet top (the z dilation); dry-floor takers sit beside the run within `topRows = (surf + 254) / 255` rows of its bottom row (the y dilation, or the same group across x); spill takers are the horizontally adjacent cell at the run bottom.

- A 4x4x4 tile (the stable-fill skip design under #747; not in the code) is not a refinement of the 16x4x1 group: a group spans all 16 x and one z layer, so it intersects four tiles in x and one layer of each tile, and neither unit nests in the other. Counts of "skipped tiles" and "skipped groups" are not comparable. A finer skip must wake every write target (run-range closure) or dem/cap are left unapplied - see `water.deadend-dry-cell-pass2-skip`.

- Related: `water.switch-fluid-cpu`, `water.deadend-dry-cell-pass2-skip`.

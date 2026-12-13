---
id: water.subsystem-dry-cell-groups
title: The dry-cell group skip: 64-cell groups, gmask/gon masks, the CPU twin of fluid_groups.comp (#747/#675)
kind: subsystem
area: water
topics: [fluids, cpu-tick, gpu, dry-cell, switches]
sources: [src/engine/fluidkernel.h:Grid, src/engine/fluidkernel.cpp:RunPass, src/engine/fluid.cpp:Brick, "#747", "#675"]
paths: [src/engine/fluidkernel.h, src/engine/fluidkernel.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 b992aa01 kb-fold-water-proposals-747
status: draft
---
The CPU kernel skips dry 64-cell groups - the twin of the GPU's `fluid_groups.comp` (#675; the CPU twin is #747). A "where does the tick cost go" census must count cells by group and skip state, not only by brick.
- Each 16x16x16 brick splits into 64 groups of 64 cells shaped 16x4x1 (group index = local >> 6; the `Grid` comment writes it as z * 4 + y / 4): four y-groups per z layer, 16 z layers.
- Per slot `Grid::gon` is a 64-bit "run this group" mask; `Grid::gmask` holds the wet-group masks of a ring of three substeps (6 uint32 words; index slot * 6 + substep * 2 + word), and `Substep` runs a group that was wet in either of the last two substeps or borders one. `BeginTick` seeds the first substep's masks from the packed cell words; across each face, `Substep` widens the set with the neighbouring brick's wet groups, so wetting relays across bricks. `RunPass` visits only the groups `gon` sets (an all-ones `gon` runs the whole brick).
- `Brick::cpuMask[4]` carries each brick's group state between ticks; the CPU pack/unpack glue relays it into and out of `gmask` (`water.contract-brick-kernel-state`).
- `RAYLIBGAME_FLUID_GROUPS=0` disables the skip; `FLUID_CPU_FULLFIRST=1` forces full processing on the first tick (both names are in the audit's `kNonSim` list; `water.contract-fluid-sim-switches`).
- Related: `water.switch-fluid-cpu`, `water.deadend-dry-cell-pass2-skip`.

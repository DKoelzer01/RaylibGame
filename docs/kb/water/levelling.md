---
id: water.levelling
title: "The levelling pass: how connected water finds one level (U-bends, flooded chambers)"
kind: subsystem
area: water
topics: [fluids, levelling, pressure]
sources: [src/engine/fluid.cpp:LevelSite, src/engine/fluid.cpp:LevelEvery, src/engine/fluid.cpp:CellKey, src/engine/fluid.cpp:GpuDelta, src/engine/fluid.cpp:TakeKind, "#1168", "#1855"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
The kernel moves water down and sideways. Two things let water rise on the far side of a full body: the kernel's
pressure pass (`water.switch-fluid-pressure`) and the host's slower **levelling pass**, `LevelSite` in
`src/engine/fluid.cpp`, run from `RunJob` under `simMx`.

**When.** Every `LevelEvery()` host steps: 15, 30 or 60 for under 300, under 1500, or more awake bricks (60 steps = 1 s).
`RAYLIBGAME_FLUID_LEVEL=0` turns it off.

**What it does.**
1. From each full cell in ready, active bricks it floods through **full cells of one kind**: a component, capped at
   150000 cells (a larger one is skipped).
2. The component's leaves are its open surfaces: partial cells, and empty cells above full ones.
3. It levels only a component with **two or more separate open surfaces of at least 1 m^2 each** (16 leaf cells at
   0.25 m): the arms of a U-bend, a flooded chamber. One open surface is the kernel's job.
4. Target: with a source in the component, the source's surface; otherwise the level the component's own volume fills
   to (bisection). Skipped when the surfaces already agree within 0.3 m (`kLevelSpread`), or within 0.25 m of a source
   (`kLevelNear`), or when the worst cell is under 6 units off.
5. It moves 30% of the difference a pass. With a source it only raises. Without one, rounding is carried so the body
   keeps its volume.

**Rules it follows** (keep them in a change):
- cells are keyed with `CellKey`, never `Key` (`water.gotcha-cell-key-overflow`);
- a cell filled from empty gets its kind through `TakeKind`;
- (the old GPU mirror deltas, `GpuDelta`, went with the GPU sim, #4907: a host change writes the cells directly);
- a small nudge (at most 2 x `kSettleDiff`) does not wake a settled brick, or resting ponds would never sleep.

Do not: use levelling to move water between kinds; lower a source-fed body; run it per tick (it walks every full cell).
Not checked: how levelling and the pressure pass share the work when both are on (both are on by default).

Cost and marks (#3511, PR #3542): the regular slow tick seen in `fluid/flow` was this pass, not a GPU read-back: every 15
steps (30 or 60 with 300+ / 1500+ awake bricks) `LevelCollect` walks every full cell joined to an awake brick (about
300,000 cells steady, 1.3-1.8 M while a lake is awake). It now marks cells in two bit sets on each `Brick` (stamped per
pass and per body) and steps through `Brick::nbr` instead of hashing cell keys: 237 -> 24 ns a cell, same cells in the same
order (the pass carries rounding cell to cell). The marks are per-pass state, not saved (+1 KB per brick). The
`fluid/flow` check "fluid step, worst 1 s rolling mean" (limit 30 ms) still failed after this (staging too): what is left is
brick classification of the ~1300 bricks a dig wakes (look at Classify, not at this pass). Source: the proposal's own
timings (dev PC, -O3), not re-measured. (unverified)

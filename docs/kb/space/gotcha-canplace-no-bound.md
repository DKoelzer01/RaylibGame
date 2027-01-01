---
id: space.gotcha-canplace-no-bound
title: Plot::canPlace checks cell occupancy only - place() grows the plot box
kind: gotcha
area: space
topics: [plots, benches]
sources: ["src/engine/plots.cpp:Plot::canPlace", "src/engine/plots.cpp:Plot::place", "src/engine/plots.cpp:Plot::growBox", "src/engine/plots.cpp:Plot::shrinkBox", "src/engine/fluid.cpp:PartSnaps", "src/engine/plots.cpp:Plot::placeFree", "#3289"]
paths: [src/engine/plots.h, src/engine/plots.cpp, src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 kbpilot
status: draft
---
`Plot::canPlace` (src/engine/plots.cpp) refuses a part only when a footprint cell is occupied or a microblock bit blocks it (#3405); it never checks a plot extent, so it does not test that the part lies inside the plot's current box. `Plot::place` bumps the version before its touches and calls `growBox` for every placed cell; `growBox` extends `boxMin`/`boxMax`. `Plot::remove` calls `shrinkBox` for every removed cell; `Plot::retype` requires an identical cell set, so it never grows the box. So a synthetic or bench site can place a grid wider than the plot's first box with no bound failure, and it exercises the same path real sites use (a site job placing parts). Cells are 0.5 m (`kCellSize`); a 2x2x2-cell part such as `PartType::Block` on a 2-cell stride has disjoint footprints.

**Do not** add a bounds check to `canPlace` casually: no plot-size constant exists to check against (the box starts empty and only grows), and `place` grows the box on purpose. The `fluid.cpp` `PartSnaps` test `IncrementalSnapshotEqualsFullRebuild` places cubes at x=0 and x=20 cells of one plot; whether any test would fail under a bound is not checked.

Free-placed furniture (`IsFreePlaceable`: Table..Seat, #3289) has no extent check either: `Plot::placeFree` refuses on type and on `canPlace`, clamps `ox`/`oz` to 0..15 and takes `yaw10` mod 3600 (`Plot::placeDecor` wraps a negative yaw first).

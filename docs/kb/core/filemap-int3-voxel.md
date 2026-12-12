---
id: core.filemap-int3-voxel
title: Int3 voxel-cell keys: where the build system's cell coordinates live
kind: filemap
area: core
topics: [voxel, plots]
sources: ["src/engine/voxel.h:Int3", "src/engine/plots.h"]
paths: [src/engine/voxel.h, src/engine/plots.h]
confidence: code-verified
verified: 2026-12-12 879ace52 kb-core-cards-redo
status: draft
---
`struct Int3 { int x, y, z; }` is defined at src/engine/voxel.h:34 with `operator==` only. The `std::hash<Int3>`
specialization (src/engine/voxel.h:39-46, primes 73856093, 19349663, 83492791) makes it a key for every `unordered_map`
of cells.

Heaviest users on staging (whole-word hits): src/engine/plots.cpp, src/engine/factory.cpp, src/engine/plots.h,
src/space/structures.cpp, src/space/buildtool.cpp, src/space/main.cpp, src/engine/plotmicro.cpp, src/engine/fluid.cpp,
src/space/settlementrooms.h, src/engine/micromesh.cpp, src/space/stationvolumes.h.

Roles in src/engine/plots.h: `Part::origin` "plot cell of the part's origin cell" (src/engine/plots.h:147),
`MicroEdit::lo/hi` box (src/engine/plots.h:179), `SectionChange::key` (src/engine/plots.h:186), `Plot::cells`
occupied-cell map to part index (src/engine/plots.h:202), `Plot::changedCells` since the grass last looked
(src/engine/plots.h:203).

Look-alikes that are NOT Int3: `CInt3` (src/engine/conduit.h:19, conduit slots, it has `operator<`) and `MbInt3`
(src/engine/multiblock.h:19, multiblock definition frame). Forward declarations of Int3: src/space/buildtool.h:24,
src/space/ptaction.h:12.

See also core.gotcha-int3-equality-only: no `!=`, no `<`, no `[]`, no `operator[]`.

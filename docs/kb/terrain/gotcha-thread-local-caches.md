---
id: terrain.gotcha-thread-local-caches
title: Per-thread caches in the field: three ways they bite
kind: gotcha
area: terrain
topics: [threads, caches, determinism, mingw]
sources: [src/engine/voxel.cpp:CachedColumn, src/engine/voxel.cpp:IslandInCell, src/engine/voxel.cpp:PlanetField::pondOfCell, src/engine/underground.cpp, src/engine/voxel.h:DensityField, "#485", "#1133", "#180", "#2525"]
paths: [src/engine/voxel.cpp, src/engine/underground.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
The field is shared read-only with the workers, so its hot lookups keep small `thread_local` caches
(`pondOfCell`, `IslandInCell`, `CachedColumn`, one in `underground.cpp`). Three traps:

- **Crash at thread exit.** Under MinGW a `thread_local` with a destructor (`unordered_map`, `vector`) crashed
  when a worker ended (#485, #1133). Use a fixed array of plain data, or a pointer that is never freed.
- **Stale hit.** Key on the field as well as the cell (`e.f == this`, `cacheOwner`): another body reuses cell
  numbers (#180).
- **A coarse cache is not a function of the point.** `CachedColumn` returns the strata column of the first point
  asked in a 16 m cell; which comes first depends on the thread. Fine for materials; never for anything hashed,
  stored or compared between machines (#2525): call `strataColumn` at the exact point there.

New lazy state on `PlanetField`: exact per key behind `std::call_once` or a locked shard, or a per-thread cache
that only speeds up an exact answer.

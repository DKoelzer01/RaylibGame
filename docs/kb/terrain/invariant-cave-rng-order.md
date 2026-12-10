---
id: terrain.invariant-cave-rng-order
title: A cave cell's random draws depend only on (seed, cell, band)
kind: invariant
area: terrain
topics: [caves, determinism, multiplayer]
sources: [src/engine/voxel.cpp:CaveCell, src/engine/voxel.cpp:CaveCellKey, src/engine/voxel.cpp:CaveCellHash, "#1055", "#2070"]
paths: [src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
`CaveCell` seeds one `std::mt19937` with `CaveCellHash(key) ^ 0x9E3779B9` and draws every choice for the cell
from it in a fixed order. `CaveCellHash` mixes only seed, cell x/y/z and band. The cache key `CaveCellKey` also
holds `epoch` and `baked`, but only its equality test uses them: a cell built before and after the bake arrives
draws the same numbers.

Why: host and client must build the same caves (#1055: the cell cache was once keyed without the field's state, and
a joined client computed another world fingerprint).

Consequences for a change:
- adding, removing or reordering a draw moves existing caves in every world;
- a new feature draws from its own hash (as the giant crystals do), never from the cell's shared stream, so
  the caves that exist stay put. Prove it: the density hash is the same with the feature off
  (`terrain.recipe-cave-change-check`);
- older switches may shift later draws when off (not checked per switch): their A/B compares volumes and costs;
- never seed from time, thread id, pointer values or anything the bake changes.

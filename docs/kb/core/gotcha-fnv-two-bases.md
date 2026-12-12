---
id: core.gotcha-fnv-two-bases
title: Two different FNV-1a 64 offset bases are hardcoded across the codebase
kind: gotcha
area: core
topics: [hashing, determinism, golden-hashes]
sources: ["src/engine/world.cpp:Region_Hash", "src/space/scenario.cpp:kFnvBasis", "src/engine/gpucompute.cpp:Checksum"]
paths: [src/engine/world.cpp, src/space/scenario.cpp, src/engine/gpucompute.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2689f298 kb-cards-ui-core-inv
status: draft
---
Two FNV-1a 64-bit offset bases are hardcoded across the codebase. The real one, `14695981039346656037ull`, is used in world.cpp:Region_Hash, gpucompute.cpp:Checksum and Fnv, elites.cpp, playerrecord.cpp and the netclient.h edit/plot order hashes. A 19-digit variant, `1469598103934665603ull` (one digit short), is used by most sim hashes: erosion.cpp, factory.cpp, voxel.cpp, fluid.cpp, world.cpp's string and list hashes, scenario.cpp:kFnvBasis, recorder.cpp, combat.cpp, rivers.cpp, worldgenparams.cpp, beltsim.cpp, rotationplot.cpp, structures.cpp and hostserver.cpp.

Why it matters: golden hashes pin whichever base each subsystem used. A hash copied from a neighbouring file will not reproduce another subsystem's recorded value, and "fixing" the short base would change every golden that depends on it.

Do not assume one base. When adding a hash, match the base of the subsystem whose determinism you extend; never change an existing base without re-baselining the goldens.

---
id: space.invariant-bodies-file-order
title: Line order in bodies.txt sets seeds, body netIds and ring numbers
kind: invariant
area: space
topics: [bodies, data, seeds, netid, ring, saves]
sources: [src/engine/world.cpp:generateWorld, src/engine/bodies.cpp:LoadSystemDef, src/engine/ring.cpp, resources/data/bodies.txt, src/engine/netid.h:NetKind]
paths: [resources/data/bodies.txt, src/engine/world.cpp, src/engine/bodies.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
Bodies are created in file order (`generateWorld`), and three things depend on it:
- each single body, and each asteroid of a loose ring, draws position, seed and spin values from the world RNG;
- each gets `netId = NetId_Make(NetKind::Body, index)`, its creation index; saves and the network use it;
- each ring with an `orbit` gets `ringNo`, its place among such rings: it seeds the ring and is written in
  `ringrock <ringNo> ...` save lines.

So new asteroids, planets and moons go at the END of `resources/data/bodies.txt`; a new orbiting ring goes after
every existing ring and after its parent's line (`LoadSystemDef`). Only a `star` line makes no draws and takes no
index: it can sit anywhere.

If broken: bodies after the moved line get other seeds and spins, old saves attach plots, edits and players to the
wrong body, and built ring rocks load into another ring.

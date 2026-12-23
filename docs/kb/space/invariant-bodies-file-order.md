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
verified: 2026-12-22 46de9de1 fact-check
status: reviewed
---
Bodies are created in file order (`generateWorld`), and three things depend on it:
- each single body, and each asteroid of a loose ring, draws position, seed and spin values from the world RNG;
- each gets `netId = NetId_Make(NetKind::Body, index)`, its creation index; saves and the network use it;
- each ring with an `orbit` gets `ringNo`, its place among such rings: it seeds the ring and is written in
  `ringrock <ringNo> ...` save lines.

So new asteroids, planets and moons go at the END of `resources/data/bodies.txt`, and a new orbiting ring after every
existing ring and after its parent's line (`LoadSystemDef`). `star` and orbiting-ring lines make no draws and take no
index.

If broken: the same world seed gives a different new world. An existing save is rebuilt from the system definition
stored in it, not from `bodies.txt`.

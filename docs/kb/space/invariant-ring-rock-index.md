---
id: space.invariant-ring-rock-index
title: A ring rock's index is its identity (netId, saves, region ids)
kind: invariant
area: space
topics: [ring, saves, netid, data]
sources: [src/engine/ring.cpp, src/engine/ring.h:RingSystem, resources/data/bodies.txt]
paths: [src/engine/ring.cpp, src/engine/ring.h, resources/data/bodies.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 fact-check
status: reviewed
---
Three things name a rock by its index in its `RingSystem`:
- the promoted body's `netId` = `NetId_Make(NetKind::RingRock, nameHash << 32 | rock)`, name `<ring>_<rock>`;
- the save line `ringrock <ringNo> <rock> strokes <N>`;
- `regionBodyId(rock) = 1000000 + ringNo x 100000 + rock`.

Rocks are generated in index order from one RNG with a fixed number of draws each. `clearLane` zeroes a radius; it never erases a rock.

Changing the `ring` line for an existing world:
- raising `count` is safe (rocks are appended); lowering it drops the highest indices;
- `extent`, the orbit altitude, `size`, `radius`, `thickness`, `maxspin` keep the indices but move or reshape every
  rock under its base: save-breaking;
- renaming the ring changes every rock netId; the line's `seed=` is not used.

If broken (rocks removed, sorted, drawn in another order): bases, edits and machines load onto another rock.

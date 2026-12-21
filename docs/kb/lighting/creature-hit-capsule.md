---
id: lighting.creature-hit-capsule
title: Creature hit capsule geometry and the strike's reach-and-facing gate
kind: gotcha
area: lighting
topics: [creatures, combat, hit-detection]
sources: [src/space/animals.cpp:AnimalCapsule, src/space/animals.cpp:Animals_SegmentHit, resources/data/animals.txt, "#3433"]
paths: [src/space/animals.cpp, resources/data/animals.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kbcards-lighting-3
status: draft
---
**Capsule (AnimalCapsule, animals.cpp).** scale = 0.6 + 0.4 x age (1.0 adult); radius r = 0.5 x max(size.x, size.y) x scale; centre = a.pos + up x (0.5 x size.y x scale) with up = normalize(a.pos), the radial direction; the axis runs along AnimalForward with half-length hl = max(0, 0.5 x size.z x scale - r). The animals.txt size columns are (length, height, width) in metres: an adult Hornhide (1.8, 1.2, 0.9) is a 0.9 m sphere centred 0.6 m above pos. Animals_SegmentHit hits when the segment comes within r + the shot radius of the axis and returns the nearest animal's index, -1 for none.

**Strike gate.** A creature swings only when huntDist is under reach + 0.4 m AND the target lies within a 75-degree cone of its heading (inFront, animals.cpp). A pinned creature (Animals_TestPin) never strikes a victim it does not face, so a scenario pins the creature about reach away with its face vector pointing at the target.

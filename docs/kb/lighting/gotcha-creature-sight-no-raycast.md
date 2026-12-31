---
id: lighting.gotcha-creature-sight-no-raycast
title: In the world creatures see through walls
kind: gotcha
area: lighting
topics: [creatures, ai, scenarios]
sources: [src/space/animals.cpp:Animals_Update, src/space/creatures.cpp:Sense_Sees, "#3268"]
paths: [src/space/animals.cpp, src/space/creatures.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Trap:** `Sense_Sees` (src/space/creatures.cpp) takes a line-of-sight flag, but src/space/animals.cpp passes `true` for every percept: sight depends on distance and light alone. Only unit tests take the blocked path.

**What to do:** a scenario cannot lose a creature behind a wall; move the player beyond the species' sight range (`sight=` in creatures.txt) and chase range. Creatures also hear: player footsteps, digging and hits emit noise (`Noise_Emit`), so keep the player still and not digging or hitting when testing that a creature forgets.

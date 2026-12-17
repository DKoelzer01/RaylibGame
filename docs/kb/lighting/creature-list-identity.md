---
id: lighting.creature-list-identity
title: The animals list shifts on every kill: net ids, spawn counts and TestPin are not stable across calls
kind: gotcha
area: lighting
topics: [creatures, testing, scenarios, netid]
sources: [src/space/animals.cpp:Animals_Spawn, src/space/animals.cpp:Animals_TestPin, src/space/animals.h:Animals_NetId, src/space/animals.h:Animals_FindNet, src/space/projectiles.cpp:Proj, "#3558", "#3433"]
paths: [src/space/animals.cpp, src/space/animals.h, src/space/projectiles.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 af46558e kbcards-lighting-3
status: draft
---
**The animals list shifts on every kill.** Kill erases the animal (animals.cpp, comment "indices shifted"), so a stored index names a different creature afterwards. Identity is the net id: record it with Animals_NetId(index) (returns 0 only for an out-of-range index; real ids are never 0) and look it up with Animals_FindNet(netId), which gives the index or -1. Pierce memory follows the same rule: Proj::passed stores net ids, not indices (#3558).

**Animals_Spawn can return 0.** Each requested animal is skipped when Ground() fails (sea, no air-to-solid crossing, terrain voxels not loaded yet at that sim time): record Animals_Count() before spawning and accept the result only when the return is above 0; in a scenario step, retry next tick instead of failing. A spawn appends, so with the count taken before, the new animal is the last index.

**Animals_TestPin writes the pose once** (pos, heading from the face vector, state Rest, flee cleared, path cleared); it does not hold the creature between calls, so a scenario re-pins every frame (the Hold pattern in tests/scenarios/magic_spell_bolt.cpp).

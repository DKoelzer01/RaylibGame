---
id: space.invariant-bodies-advance-first
title: advanceBodies, then Station_Update, then the rocket and the player
kind: invariant
area: space
topics: [main-loop, orbits, station, rocket]
sources: [src/space/main.cpp, src/engine/world.cpp:advanceBodies, src/space/station.h:Station_Update]
paths: [src/space/main.cpp, src/engine/world.cpp, src/space/station.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
Each sim step in `src/space/main.cpp` runs in this order:
1. `advanceBodies(world, dt)`: world clock, spins, orbits, sun direction;
2. `Station_Update(world)`: stations placed from the same clock ("before anything rides on them");
3. `Rocket_Update(...)`, then the player and everything else that stands on a body.

`Station_Update` takes no `dt`: it reads the world clock that step 1 advanced, and runs only while `simState == 1`.
The `dt` factors differ slightly (`space.rocket-warp`).

If broken: whatever rides a body reads last step's pose. A docked rocket or a player on a station lags by one step of
orbital motion; at 8x that was a 59 m error in the docking bug #1460 (`space.gotcha-dock-lag`).

A new system that moves with a body goes after step 2. A new system that moves bodies goes inside `advanceBodies`.

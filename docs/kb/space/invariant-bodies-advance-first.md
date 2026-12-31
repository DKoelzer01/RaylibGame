---
id: space.invariant-bodies-advance-first
title: advanceBodies, then Station_Update, then whatever rides them
kind: invariant
area: space
topics: [main-loop, orbits, station, rocket]
sources: [src/space/main.cpp, src/engine/world.cpp:advanceBodies, src/space/station.h:Station_Update]
paths: [src/space/main.cpp, src/engine/world.cpp, src/space/station.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g1
status: reviewed
---
Each sim step in `src/space/main.cpp` runs in this order:
1. `advanceBodies(world, dt)`: world clock, spins, orbits (and, with the star on, the sun direction);
2. `Station_Update(world)`: stations placed from the same clock ("before anything rides on them");
3. `Contraption_Pose(world)`: lifted bodies turn with their parents;
4. the ship, rocket and player. On foot `Rocket_Update` runs after the player; boarded, it runs in place of the player update.

`Station_Update` takes no `dt`: it reads the world clock that step 1 advanced. Steps 2-4 run only while `simState == 1`.
The `dt` factors differ (`space.rocket-warp`).

If broken: whatever rides a body reads last step's pose. A one-step lag of this size bit docking another way:
`Rocket_Dock` used the vehicle body's `worldPos`, a step behind the simulated `com`, 59 m at 8x (#1460,
`space.gotcha-dock-lag`).

A new system that moves with a body goes after step 2. A new kind of spin or orbit motion goes inside `advanceBodies`.

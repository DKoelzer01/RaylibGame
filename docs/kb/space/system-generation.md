---
id: space.system-generation
title: "From definitions to bodies: generateWorld, orbits and gravity"
kind: subsystem
area: space
topics: [bodies, worldgen, orbits, gravity, netid]
sources: [src/engine/world.cpp:generateWorld, src/engine/world.cpp:PlaceBodyOnOrbit, src/engine/world.cpp:advanceBodies, src/engine/world.cpp:BodyGravityAt, src/engine/world.cpp:GravityAt, src/engine/worldtypes.h:Planetoid, "#315", "#1274"]
paths: [src/engine/world.cpp, src/engine/worldtypes.h, src/engine/bodies.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-s2
status: reviewed
---
**`generateWorld(Scene&)`** walks the loaded `SystemDef` in file order:
- clears the star (`Star_Clear`) and the ids (`NetId_Reset`);
- a single body becomes a `Planetoid` with `netId = NetId_Make(NetKind::Body, index)` in creation order;
  `surfaceGravity` = the line's gravity, or `AutoSurfaceGravity`. Planets and moons get a `PlanetField(seed, radius,
  airless)` and `gravityRadius = radius`;
- every single body draws from the world RNG: three position values, a seed and a spin value, even when the line
  gives them;
- a `star` line calls `Star_Configure` and makes no body and no draws;
- a ring with an `orbit` becomes a `RingSystem`, seeded from `worldGen.lastSeed` (the world seed) xor the ring number x
  2654435761; the line's `seed=` is not used; no draws;
- a loose ring (no orbit) becomes `count` asteroids named `<name>_<body index>`, each with its own draws;
- at the end, bodies on orbits clear lanes in the rings (`RingSystem::clearLane`).

**Orbits** are circular and analytic. `setOrbit`: `orbitRate = sqrt(GM / r^3)`, GM = parent `surfaceGravity` x
`gravityRadius`^2. `PlaceBodyOnOrbit(Planetoid&)`: angle = `orbitPhase + orbitRate x worldTime` in the parent's XZ
plane. Luna's orbit takes about 5 hours. A body with `captured` set (#1279) instead moves ballistically
(`CaptureStep`, not saved); only unit tests set it today.

**`advanceBodies(Scene&, float dt)`** advances `worldTime`, sets each body's spin angle from the clock (#315), places
orbiting bodies (parents come first in the list; `captured` ones are stepped instead), and when `Star_Active()` sets `world.sunDirection`. On a client it
also slews the clock toward the server's (#339). Analytic orbits are not
integrated, so they cannot drift and a save needs only the clock. It must run first in a step
(`space.invariant-bodies-advance-first`).

**Gravity.** `BodyGravityAt`: inverse square outside `gravityRadius`, linear down to 0 at the centre inside it.
`GravityAt(Scene&, Vector3 renderPos)` sums all `Planetoid`s in render-space floats (the rocket's global path and the
player). With frames on (the default), a flying rocket in a body frame uses `Frames_Acceleration`, and so does the player
only while airborne on the frame path (`Player::frameGravity`); a grounded player still uses `GravityAt` through
`FeltGravity` (`water.body-frames`).

**`Planetoid` fields this area owns** (worldtypes.h): `kind`, `profile`, `surfaceGravity`, `gravityRadius`,
`orbitParent`, `orbitParentId`, `orbitRadius`, `orbitRate`, `orbitPhase`, `ringNo`, `ringRock`, `vehicle`, `freeFall`,
`freeFallAcc`, `netId`. Lookups: `Planetoid::find(id)` (runtime id), `Planetoid::findNet(netId)` (stable).

Why the forced RNG draws: adding `seed=` or `position=` to one line must not change every later body.

Do not: key anything saved or sent by `Planetoid::id` (runtime; use `netId`); add an RNG draw for a new kind without
checking that old seeds still give the same world.

---
id: core.position-spaces
title: Which space each thing's position is stored in (player, animals, vehicles, shots)
kind: subsystem
area: core
topics: [doubles, frames, player, animals, vehicles]
sources: [src/engine/player.h:Player, src/space/animals.h, src/space/creatures.h, src/space/projectiles.h, src/space/ship.h, src/space/avatar.h, src/engine/worldtypes.h:Planetoid, src/engine/frames.cpp, src/engine/netproto.h, src/engine/audiospatial.h]
paths: [src/engine/player.h, src/space/animals.h, src/space/creatures.h, src/space/projectiles.h, src/engine/worldtypes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Read the declaration before you write a spec that moves or compares positions; mixing spaces compiles and is wrong.

| thing | field | space |
|---|---|---|
| player | `Player::position` (DVec3) | absolute world, feet |
| player | `Player::velocity`, `forward`, `up` (Vector3) | world axes, units/s |
| player | `Player::nearest` (Planetoid*) | the body it collides with; gravity is summed over every body |
| player | `Player::frame` (FramePos) | body frame state, only meaningful with `RAYLIBGAME_FRAMES=1` (`water.body-frames`) |
| remote avatar | `position` (DVec3, avatar.h) | absolute world, interpolated |
| animals, creatures | `Vector3 pos` + heading | **body-local** of their body (animals.h, creatures.h); `Animals_Position(index)` returns body-local |
| projectiles | `DVec3 pos` | **body-local** (projectiles.h) |
| net messages | `uint64_t body` + `DVec3 pos` | a body NetId and a position (netproto.h entries, shots, events) |
| asteroid ship | `position` (DVec3, ship.h) | absolute world |
| audio sources | `DVec3 pos` (audiospatial.h) | global |
| a body | `Planetoid::worldPos` (DVec3), `spinAngle[3]` (double) | absolute world |

Vehicles and stations are bodies: a flying rocket is a `Planetoid` with `vehicle = true` (saved by the rocket code, not
as a body); a station is a vehicle body with `freeFall = true`. Loops over bodies for ground, streaming, audio and
saving skip `vehicle` bodies (world.cpp, audio.cpp), and frame selection skips a vehicle that is not in free fall
(frames.cpp, player.cpp).

Converting: body-local <-> world through the body (`core.body-transforms`); never subtract a body-local position from
a world one.

Why body-local for animals and shots: they live on one turning, orbiting body; in its space the ground is still, so no
spin or orbit term enters their step.

Known trap: body poses advance before the rocket and its substeps; a value built from positions taken at two different
instants jumps by metres (`core.gotcha-two-instants`).

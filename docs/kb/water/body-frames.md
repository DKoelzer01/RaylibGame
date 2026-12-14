---
id: water.body-frames
title: Plan 11 body frames: Fixed and Centred frames, in doubles, behind a switch
kind: subsystem
area: water
topics: [frames, physics, plan-11, doubles]
sources: [src/engine/frames.h, src/engine/frames.cpp:Frames_On, src/engine/frames.cpp:Frames_Choose, src/engine/frames.cpp:Frames_AltitudeLine, src/engine/frames.cpp:Frames_Soi, src/engine/frames.cpp:Frames_Acceleration, src/engine/world.cpp:Planetoid::toLocalOf, src/space/gamesave.cpp, "#667", "#2113", "#1703", "#1412", "docs/notes/testing.md"]
paths: [src/engine/frames.h, src/engine/frames.cpp, src/engine/world.cpp, src/engine/player.cpp, src/space/rocket.cpp, src/space/gamesave.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
**Goal (#667).** Physics runs in the frame of the body a thing is near, never in the global frame. The global frame is
only the hub between frames and the start of drawing; the floating render origin never enters frame code (frames.h).

**Two frames a body** (`FrameKind`):
- `Fixed` (0): the body's centre and its own turning axes (the voxel space). Terrain, parts and water are static
  there, so collision sees no spin or orbit. Used below the body's altitude line.
- `Centred` (1): the body's centre, axes parallel to the global ones (no spin). Orbits and flight above the line.

**Types.** `FrameRef { body (uint64_t NetId), kind }`; `FramePos { frame, pos, vel }` (DVec3, metres and m/s; in Fixed
`vel` is the speed against the ground); `BodyPose { centre, vel, acc, omega (DVec3; omega in global axes, rad/s),
R[3][3] (double; rows map body-local into global axes) }`.

**Functions.** `Frames_Pose(body)`; `bool Frames_PoseOf(netId, out)` (a loaded body, else a ring rock that is only an
instance, from the clock); `Frames_ToGlobal`, `Frames_FromGlobal`, `Frames_Convert` (bool: false if the frame's body
is not loaded); `Frames_GravityGlobal(bodies, posGlobal)`; `Frames_Acceleration(bodies, f, spinForces = true)`:
gravity minus the frame body's own acceleration, and in Fixed also Coriolis and centrifugal terms (the user's
decision, frames.h; `spinForces = false` leaves them out for an A/B); `Frames_AltitudeLine(body)`; `Frames_Soi(body)`;
`Frames_Choose(bodies, posGlobal, current, contact = false)`.

**Lines and hysteresis.** Altitude line above the surface radius: `BodyKind::Planet` 35 km (the top of the air);
`BodyKind::Moon` max(2 km, 0.2 R); every other kind (asteroids, ring rocks) has no Centred zone. SOI from the centre:
an orbiting body a (m/M)^0.4, at least 2 R; a loose asteroid 10 R; a root body everywhere. `Frames_Choose` takes the
smallest SOI that holds the point. The current body is kept out to 1.03 x its SOI, another is entered inside 0.97 x;
the line is crossed upward at 1.05 x and downward at 0.95 x; `contact` forces Fixed. A flying rocket (a vehicle not in
free fall) and a body with NetId 0 are never frames; a station is.

**The switch.** `Frames_On()` is on unless `RAYLIBGAME_FRAMES` starts with `0`; on by default since F8a (#2114)
(`water.switch-frames`). code_refs at 6d75b96e: 32 uses in 12 files (19 in src: world.cpp, player.cpp, rocket.cpp,
gamesave.cpp, rocket_test.cpp; 13 in tests/scenarios). `Planetoid::toLocalOf(worldAbs, renderOrigin)` returns the
body-local float position: with frames on from the double transform of `worldAbs` (the origin is not used), off from
the float render-space path.

**Saves.** gamesave.cpp writes `player_frame <netId> F|C <pos xyz> <vel xyz>` after `player_vel` when frames are on,
the player has a frame body and is not in fly mode. The line is applied on load only with frames on; otherwise
`player_body`'s spot stands.

**Where it stands (issues read 2026-12-04):** F1 #1143, F3 #1277, F5 #1457, F7a #2074 closed; F4 cameras #1412, F8b
#2113 (delete the pre-frames paths) and the rendering track #1703 (Lighting and Graphics) open. On by default (F8a) was
approved by the user 2026-11-27 (#667 comment) but is not in staging at 6d75b96e.

**Tests.** `water.test-map`.

Do not: refer to a body by pointer or runtime `id` in a frame (NetId only); put the render origin into simulation
code (static check 4, the renderOrigin ratchet: docs/notes/testing.md); assume frames are on.

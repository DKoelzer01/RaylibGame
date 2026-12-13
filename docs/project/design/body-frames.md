# Body frames

State: Flagged (features.md, 2026-12-08). Area: water (the Water session owns the core; Lighting owns the rendering
track).

Flag: RAYLIBGAME_FRAMES=1 turns it on; off by default on staging (checked 2026-12-08: `Frames_On()` is on only when the
value starts with `1`). Tracking: #667 (Plan 11: body-relative physics frames), #2114 (F8a, on by default, approved
2026-11-27, draft PR waiting on a playtest build and the coordinator's go), #2113 (F8b, delete the old paths), #1412
(F4, cameras), #1703 (rendering track), #1698 (F6, animals and rocks).

Sources (condensed here on 2026-12-08; the originals stay where they are):

- Plan 11, Body frames (web page, draft for approval 2026-11-16): https://claude.ai/artifact/2nJjsd4cSHYP6rj4UAnxSK
- #667 body and comments: the user's answers to questions 1-8 (2026-11-16), scheduling rulings (2026-11-16, 11-19,
  11-20), the implementation plan (2026-11-20), F0 baselines, default-on checks (2026-11-27/28), F8a approval.
- Issues #1703, #2113, #2114, #1412; states of #1129, #1143, #1146, #1277, #1381, #1457, #1698, #1702, #2074, #2081,
  #2083, #336, #1759.
- docs/notes/decisions.md (Plan 11 order and priority, stations as Fixed frames, the rendering track).
- Knowledge cards water.body-frames, water.state, water.state-owner-answers; code_grep of RAYLIBGAME_FRAMES on staging.

## What it is

Physics no longer runs in the global coordinate system. Every simulated thing near a body keeps its position and
velocity in that body's frame, in doubles: a frame that turns with the body near the ground (terrain, parts, water and
trees are static there, so collision never sees spin or orbit), and a non-turning frame centred on the body above an
altitude line and in orbit. Frames switch at that line and at sphere-of-influence (SOI) boundaries as you travel, in the
way KSP switches SOIs. The global frame and the floating render origin are left for drawing only, and a headless server
never has a render origin. It replaces a long chain of per-system carries and `surfaceVelocity` subtractions, each of
which produced bugs (#46, #78, #127, #263, #271, #387's speed tag, #551 and earlier fixes).

## Design

Frame kinds:

- Fixed(body): the body's centre and its own turning axes (the voxel space). Used on or near a body below its line.
- Centred(body): the body's centre with axes parallel to the global axes. Used above the line and in orbit.
- Attached(vehicle): a vehicle's or station's axes, for seated crew (planned in the design; the code has Fixed and
  Centred only (water.body-frames)).
- Global: drawing and the hub between frames only.

State: `FramePos { frame (body NetId, kind), pos, vel }` in doubles; in Fixed, `vel` is the speed against the ground,
so standing still is v = 0 and no carries are needed. Bodies are named by NetId (#317), never by pointer or runtime id,
because promoted ring rocks get a new id on each promotion. Body poses are pure functions of the sim clock (#315), so any
machine with the synced clock computes the same poses, including ring rocks that are only instances. Transforms use the
double spin angle, which removes up to 3.2 cm of quantisation from the old float Euler angle.

Switching:

- Altitude line: planets at the top of the air, 35 km for Terra; moons max(2 km, 0.2 R), 2 km for Luna; asteroids and
  ring rocks are Fixed over their whole SOI. Crossed upward at 1.05 x and downward at 0.95 x the line; any contact
  forces Fixed. At the switch the velocity gains or loses omega x r (about 166 m/s at 35 km over Terra's equator), so
  the global path has no jump.
- The orbit threshold -- when the HUD says IN ORBIT and the tier-7 quest counts -- is 40 km
  (rocket.h kRocketOrbitAltitude, #3693), above the up-switch at 36.75 km, so orbit is always claimed in
  a Centred frame; 35 km is only the air top and the frame line.
- SOI: today's Laplace rule (r = a (m/M)^0.4, at least 2 R; loose asteroids 10 R; root bodies everywhere); the
  smallest SOI holding the point wins; enter at 0.97 x, leave at 1.03 x. Checks run every substep (1/120 s).

Forces in Fixed: gravity of every body, minus the frame body's own acceleration, plus Coriolis and centrifugal for
anything not grounded. Walking stays as before (the walk controller sets the velocity). Coriolis is applied as a
rotation of v so the step stays stable. Gravity is summed in doubles from a per-step pose cache instead of the
render-space `GravityAt`. Collision in Fixed samples the density field directly from body-local positions (no per-sample
float matrix inverse); landing speed is simply -v.n.

Cameras and drawing: the camera comes from the followed `FramePos`, interpolated in its frame. The fly camera is its own
`FramePos`, Fixed under 2 radii and Centred beyond. `renderOrigin` follows the camera only, and a static check (the
renderOrigin ratchet) keeps it out of simulation code. The rendering track (#1703) moves shadows, particles, creature
culling and lights, wind and network interest checks to body-local space, with one per-body transform at draw time.

Saves: frame lines (`player_frame`, `rocket_frame`) with the body NetId, kind, position and velocity, read when frames
are on; older saves are converted on load with a backup. Multiplayer snapshots carry the frame ref; a switch is a change
of frame ref; prediction (#327) runs in the server's frame.

## Decisions

- Request and scope (user, 2026-11-16, #667): decouple physics from the global frame and switch SOIs as the player
  travels.
- Plan 11 questions 1-8 (user, 2026-11-16, recorded in a #667 comment; the design page still shows them as open):
  1. Coriolis and centrifugal are included for anything airborne (falls, projectiles, rockets, items); walking is
     unchanged.
  2. "Up" stays radial, not tilted by spin.
  3. Terra's line is 35 km, the top of the air; Luna 2 km.
  4. Inside moving vehicles: seated crew (Attached), an artificial-gravity module for ship or station floors, and
     without one realistic physics (weightless while coasting, thrust felt). Plan 11 builds the seated case; the module
     and in-vehicle movement come with stations (#336).
  5. Old saves are converted on load.
  6. Time skips while a vehicle coasts propagate it along its orbit.
  7. The telescope gets tracking that locks onto a body and cancels the planet's rotation.
  8. Build order approved: F0-F2, then F3/F4/F6 back to back with one agent at a time, then F5, F7, F8.
- Scheduling: after the water system is mostly done (user, 2026-11-16); may start once the water finish list is done,
  each step behind a switch, old saves converted with backups (2026-11-19); top priority because "many future changes
  will rely on it" (2026-11-20); P0 (decisions.md, 2026-11-19 to 21), then P1 as Water's main task (2026-11-27).
- Stations become Fixed(station) frames in F5 with a free-fall term (2026-11-22).
- Before default on (coordinator, 2026-11-21): a measured `--record-compare` of off against on, and a longer asteroid
  ride capture covering the landing. Both were posted on #667 (2026-11-27/28).
- Rendering track (user, 2026-11-23, #1703): graphics move to body-local space too; Lighting does it, Water owns the
  core.
- F8a (user, 2026-11-27 via the coordinator): frames on by default, `0`/`false`/`off` as the escape for one playtest
  cycle, merged after a playtest build is installed. F8b then deletes the old paths and the switch.

## Build status and steps

| Step | What | Issue | State (2026-12-08) |
|---|---|---|---|
| F0 | Baselines, scenarios (frames/still, long-fall, orbit-closure, soi-trip) | #1129 | Closed |
| F1 | Frames core, double body poses | #1143 | Closed |
| F2 | The player in frames (folds in #314) | #1146 | Closed |
| F3 | Gameplay readers and aim rays | #1277 | Closed (#551 closed) |
| F4 | Cameras, render-only origin | #1412, #1381 | #1381 closed, #1412 open |
| F5 | Rockets, the ship, stations | #1457 | Closed |
| F6 | Animals, ring rocks, other bodies | #1698, #1702 | Part 1 (#1702) closed, #1698 open |
| F7 | Saves and migration | #2074, #2081, #2083 | Closed |
| F8a | On by default | #2114 | Draft PR, open |
| F8b | Delete the pre-frames paths and the switch | #2113 | Open, prep on a branch |
| Track | Rendering in body-local space | #1703 | Open, blocked on #2114 |

Default-on checks (#667, 2026-11-27/28): standing differs 2.9% (sub-pixel edges; off against off 0.000%), the asteroid
ride trajectories match within ~5 cm (the airborne view turn differs by design), the fly-camera cut comes a few frames
later. Known flaky: `frames/build-hold(-pose)` about 10% (#1759).

## Open questions

- When F8a merges: it waits on a playtest build and the coordinator's go (approved 2026-11-27, still a draft on
  2026-12-08).
- Which systems still read render-origin floats with frames on: not listed; F8b and the renderOrigin ratchet are the
  count (water.state-owner-answers).
- The telescope tracking (answer 7) and the Attached frame for seated crew (answer 4) have no step issue found here
  (guess: they fall to F4 and #336).
- Save format number: answered 2026-12-08 (user): format 14, as the #667 implementation plan says.

## Not reached

- The F0 baseline table in full and the default-on capture tables (only their summaries were read).
- Research report r-944f63b4 (gravity and SOI profiles per body), cited on #667.

---
id: space.contract-frames
title: "Space and body frames: who owns what in a rocket's flight"
kind: contract
area: space
areas: [space, water]
topics: [frames, rocket, station, plan11]
sources: [src/space/rocket.cpp:FlightStep, src/space/station.cpp:Station_Update, src/engine/frames.cpp, src/engine/player.cpp, "#667", "#1457", "#2074", "decisions.md 2026-11-22"]
paths: [src/space/rocket.cpp, src/space/station.cpp, src/engine/frames.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-factcheck
status: reviewed
---
Body frames (Plan 11, #667) are Water's: `water.body-frames`, `water.frames-doubles-netid`, `water.switch-frames`
(`RAYLIBGAME_FRAMES`, on by default since F8a #2114; `=0` escapes). This card is the boundary.

**Water (frames.cpp) promises:**
- `Frames_On()`; `Frames_Acceleration(bodies, framePos)` (felt acceleration in a frame: gravity minus the frame
  body's own, plus Coriolis and centrifugal in Fixed: do not add those again); `Frames_Choose` and `Frames_Convert`
  (which body's frame, and the state re-expressed in it); `Frames_Pose(body)` (a body's pose and acceleration).
- A flying rocket is never a frame; a station is one (`vehicle && !freeFall` is skipped).

**Space (rocket.cpp, station.cpp) promises:**
- The rocket keeps both a global state (`com`, `vel`) and a frame state; with frames on the frame state is the truth
  and the global one is derived.
- The frame is switched only at a step's last substep (`space.invariant-frame-switch-last-substep`).
- Each station body has `freeFall = true` (set when it is created), and every `Station_Update` sets
  `freeFallAcc` = the parent's acceleration plus its own two-body gravity, so a player in a station's frame floats.
- The frame state is saved as `rocket_frame` (`space.contract-saves`).
- With frames off, everything still works on the global path (`GravityAt`).

**Open at the boundary:** rocket drag still uses rocket.cpp's own air top instead of the world file's air (noted in `worldprofile.h`); the "in orbit" altitude is `kRocketOrbitAltitude` (rocket.h, #3693), not the air top; telemetry uses the strongest pull, not the frame
(`space.gotcha-telemetry-dominant`). Terra's orbit round the star is not done yet (#1273; Terra sits at the origin).

**Ruling (decisions.md 2026-11-22):** stations become fixed station frames with a free-fall term in step F5.

Tests on the boundary: the `-pose` twins and `rocket/frame-save` (`space.test-map-scenarios`),
`water.test-map-frames-scenarios`.

Do not: change `Frames_*` from a space task, or call `Frames_Convert` mid-step. Ask Water.

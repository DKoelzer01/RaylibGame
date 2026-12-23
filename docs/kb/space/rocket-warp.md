---
id: space.rocket-warp
title: "Time warp: what speeds up with a coasting rocket"
kind: subsystem
area: space
topics: [rocket, warp, time, main-loop]
sources: [src/space/rocket.cpp:Rocket_Warp, src/space/rocket.cpp:Rocket_SetWarp, src/space/rocket.cpp:Rocket_Update, src/space/main.cpp, src/engine/world.cpp:advanceBodies]
paths: [src/space/rocket.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-factcheck
status: reviewed
---
**Levels.** `kWarps = {1, 2, 5, 10, 25, 50, 100}`; `Rocket_SetWarp(level)` takes 0..6 (level 6 = 100x).
`float Rocket_Warp()` returns the factor, and 1.0 unless the state is `RocketState::Flying`.

**When it is allowed.** `Rocket_Update` drops the warp to level 0 unless the rocket is flying, the throttle is 0, it
is above the air (`kAirTop` = 35,000 m on a planet with air) and at least 2,000 m up.

**What is multiplied** (in `src/space/main.cpp`, each sim step): the `dt` passed to `advanceBodies` (world clock, body
spin and orbits), to `Rocket_Update` aboard, to `Farm_Update` (crops grow on world time) and the world-time argument
of `Animals_Update`. Stations follow because `Station_Update` places them from the world clock. The on-foot
`Rocket_Update` call gets plain `simDt`.

**Accuracy.** A warped step is still cut into substeps of at most 1/120 s (`space.rocket-flight`), so 100x costs up
to 100x the flight substeps per frame. Scenario `rocket/orbit-closure` flies 10 orbits at level 6 and allows 600 m
of drift; `rocket/soi-trip` uses level 2 (5x).

Why only coasting: thrust, drag and contact need the player's input and fine steps; a coasting orbit does not.

Do not: multiply a new system's `dt` by `Rocket_Warp()` unless it should run on world time; player movement and
physics on foot must not warp. The factors differ per call: `advanceBodies` gets `simDt x timeScale x gDebugTimeScale x
Rocket_Warp() + timeSkip`; the boarded `Rocket_Update` gets `simDt x timeScale x Rocket_Warp()` (no
`gDebugTimeScale`), so the debug time scale moves bodies but not the rocket.

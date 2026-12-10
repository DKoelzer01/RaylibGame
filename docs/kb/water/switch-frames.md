---
id: water.switch-frames
title: RAYLIBGAME_FRAMES: body frames, off by default on staging
kind: switch
area: water
topics: [frames, plan-11, env]
sources: [src/engine/frames.cpp:Frames_On, src/engine/frames.cpp:Frames_SetOn, tests/scenarios/frames_ride.cpp, "#667 comment 2026-11-28", "#2113"]
paths: [src/engine/frames.cpp, src/engine/frames.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
`Frames_On()` (frames.cpp) reads `RAYLIBGAME_FRAMES` once, on first use: on only when the value's first character is
`1`; unset or anything else (`true`, `on`) = **off**. It is not an `EnvFlag`. `Frames_SetOn(bool)` overrides it (tests).

On: player, rocket and the player's save record use `FramePos` paths (`water.body-frames`). Off: the old world-frame
paths.

Scenario twins: `frames/ride` (off) and `frames/ride-pose` (`s.env` sets `RAYLIBGAME_FRAMES=1`, tag `pose`); the same
for `build-hold`, `long-fall`, `fly-cross`, `still`.

Who confirms the default: the user. On by default (F8a; 0/false/off as the escape) was approved 2026-11-27 (#667) but
is not in staging at fa7f157d: the change waits for the coordinator's go after a playtest build. Until it merges the
code is the truth: off. Do not assume frames are on; do not flip the default in a spec; a change must work both ways
(run the scenario and its `-pose` twin); read `Frames_On` again before relying on the parse.

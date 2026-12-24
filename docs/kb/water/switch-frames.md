---
id: water.switch-frames
title: "RAYLIBGAME_FRAMES: body frames, on by default, =0 escapes"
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
`Frames_On()` (frames.cpp) reads `RAYLIBGAME_FRAMES` once, on first use: ON unless the value starts with
`0`; unset or anything else (`true`, `on`, `1`) = **on** (F8a, #2114; `RAYLIBGAME_FRAMES=0` is the escape). It is not
an `EnvFlag`. `Frames_SetOn(bool)` overrides it (tests).

On: player, rocket and the player's save record use `FramePos` paths (`water.body-frames`). Off: the old world-frame
paths.

Scenario twins: `frames/ride` and `frames/ride-pose` (the twin's `s.env` sets `RAYLIBGAME_FRAMES=1`, tag `pose`); the
same for `build-hold`, `long-fall`, `fly-cross`, `still`. Since F8a the base scenarios run with frames on too (no env),
so a base run and its `-pose` twin take the same path.

Default-on history: approved 2026-11-27 (#667 comment), landed by #4310 (F8a, first drafted as #2114); the escape is a value starting with `0`
only - `false`/`off` do NOT turn it off. It must not reach develop until the user has played with it. Do not flip the
default back in a spec; a change must work both ways (run the scenario as it is and again with
`RAYLIBGAME_FRAMES=0`; the `-pose` twin is on as well); read `Frames_On` again before relying on the parse.

---
id: ui-ux.gotcha-capture-sheet-frame-times
title: A recorded contact sheet labels frames with the recorder's clock, not the scenario's sim time
kind: gotcha
area: ui-ux
topics: [scenarios, capture]
sources: ["src/space/recorder.cpp:Recorder_ParseArg", "src/space/recorder.cpp:Recorder_Capture", "#4176", "#375"]
paths: [src/space/recorder.cpp, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 delegate s0-sheet-frame-labels-4176
status: draft
---
`--record` implies `--fixed-dt 1/60` (Recorder_ParseArg), and a recorded frame's sheet-label and GIF-pacing time is
`captured * every * dt` in Recorder_Capture, dt = `--fixed-dt` (or `--record-time-dt`, #4176, which wins over it) and
the wall clock since the first frame when neither is set. A scenario that steps its own rig faster than 1/60 s per
recorded frame - water/swe-slosh-e/-f advance 10 x 25 ms ticks per recorded frame - therefore gets sheet labels in
1/60 s steps over what is really seconds of sim (#4176). `--record-time-dt <s>` overrides only that label clock
(frame k is labelled k*every*<s> s); it does not set gFixedFrameTime, so GameFrameTime and the sim's frame time are
unchanged. `--fixed-dt` changes both: it is the sim's frame time while recording, so a scenario must not use it just
to fix its sheet labels.

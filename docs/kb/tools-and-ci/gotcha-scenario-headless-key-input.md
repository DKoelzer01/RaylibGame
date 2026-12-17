---
id: tools-and-ci.gotcha-scenario-headless-key-input
title: Scenarios cannot press keys headlessly; drive the recorder via --record flags, not F10
kind: gotcha
area: tools-and-ci
topics: [scenarios, recorder, headless, testing]
sources: [src/platform/rcore_headless.c:PollInputEvents, src/engine/playerinput.h:gFakeHeld, src/space/recorder.cpp:Recorder_ParseArg, src/space/scenario.cpp:Scenario_PrepareArgs, src/space/main.cpp:main, "tests/scenarios/rec_stop_indicator.cpp", "#1626"]
paths: [src/space/recorder.cpp, src/space/scenario.cpp, src/platform/rcore_headless.c, src/engine/playerinput.cpp, tests/scenarios/rec_stop_indicator.cpp]
supersedes: []
confidence: code-verified
verified: 2026-12-17 d1cae81e lw23-kb-card-1602
status: draft
---
A headless scenario cannot press any key: PollInputEvents (src/platform/rcore_headless.c) zeroes the pressed-key queue every frame, so IsKeyPressed(KEY_F10) and KEY_F2 stay false; there is no key-injection API, and gFakeHeld (src/engine/playerinput.h) fakes only Act bindings. The headless way to exercise the recorder is the command line: the scenario sets s.args = { "--record", name, "--frames", N, "--record-continue" }. --record-continue is required: the last frame's Finish sets finished and main's loop breaks on Recorder_Finished() before the scenario steps finish (src/space/main.cpp). --scenario-no-record only clears the harness's own recording (then just --fixed-dt is added); the scenario's own --record still parses because s.args are appended after the harness flags (Scenario_PrepareArgs, src/space/scenario.cpp). Not provable this way: F10-only behaviour - the CLI stop is a synchronous End(false), F10's stop is End(true) on a finisher thread; ui/rec-stop-indicator asserts state, not pixels.

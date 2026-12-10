---
id: ui-ux.test-map-harness-audio
title: Tests that guard the scenario harness and audio
kind: test-map
area: ui-ux
topics: [scenarios, harness, audio, testing]
sources: [tests/scenarios/harness_exit_code.cpp, tests/scenarios/harness_load_timeout.cpp, tests/scenarios/scenario_held_deadline.cpp, tests/scenarios/audio_directions.cpp, src/space/scenario.cpp, src/engine/audiomixer.cpp, src/engine/audiospatial.cpp, src/engine/subtitles.cpp, tools/ci/static_checks.sh, tools/ci/scenario_map.txt, tools/ci/nightly_scenarios.txt]
paths: [tests/scenarios, src/space/scenario.cpp, src/engine/audiomixer.cpp, src/engine/audiospatial.cpp, tools/ci/static_checks.sh, tools/ci/scenario_map.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Harness**
- Unit tests in `scenario.cpp`: `ScenarioVerdict.FailedChecksAreNamed`, `Scenario.ReplaceFileOverwrites`.
- Scenarios (owner Tools by `^harness/`): `harness/exit-code` (tags `world, harness`; a failing scenario exits 1, #2137), `harness/load-timeout` (tags `world, harness, planet`; env `RAYLIBGAME_LOAD_TIMEOUT_S`: the loading timeout fails the run, #2436), `harness/held-deadline` (file `scenario_held_deadline.cpp`, tag `world`, timeout 90): a teleport across the sandbox passes a 0.5 s sim deadline because the deadline clock stops during streaming, with and without `c.waitingFor`; a 1.5 s wall wait under `c.waitingForWall` passes a 2 s deadline.
- Static checks (`tools/ci/static_checks.sh`, hosted CI): 5 every scenario is in exactly one runner step; 8 known-failure lines carry `[<owner>, until <date>]` at most 7 days ahead (a second check also numbered 8 is the reservation clash); 9 every scenario has an owner line; 10 quarantine lines at most 14 days ahead; 11 no unexplained wall-clock read in `tests/scenarios`.
- A change to `src/space/scenario*.h|cpp` selects ALL scenarios on the runner; `simclock` too.

**Audio**
- Unit tests: `AudioMixer.*` (7, e.g. `FreeVoicesFirstThenStealOldestOfLowestPriority`, `CriticalIsNeverDropped`, `BusGainsMultiplyAndClamp`, `CriticalDucksMusicAndAmbienceOnly`); in `audiospatial.cpp` 11: `AudioSpatial.DistanceGainCurve`, `PanFollowsTheListenersRightAndWorksAtPlanetScale`, `BehindIsQuieterAndDuller`, `LowpassClosesWithDistanceAndMuffle`, `AudioEmitters.*`; `Subtitles.*` (4); `audiosynth.cpp` 5, `audioscene.cpp` 5, `music.cpp` 3, `soundscape.cpp` 3, `footsteps.cpp` 3.
- Scenarios: `audio/directions` (tags `audio, planet`; nightly only), `perf/audio-water-cave` (unverified).
- Runner map: `audio*|music|ambience|footsteps|machinesounds|subtitles` and their data files select `tag:audio`. `soundscape` and `steamaudio` match no line; `creaturesounds` selects `tag:creatures`.

No test plays sound through a device: tests check the mixer's and the spatialiser's numbers. How a change sounds needs a playtest with `RAYLIBGAME_AUDIO_V2=1`.

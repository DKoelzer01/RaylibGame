---
id: tools-and-ci.invariant-perf-soak-load-timeout-fails
title: "A perf/ or soak/ scenario fails on any loading timeout"
kind: invariant
area: tools-and-ci
topics: [scenarios, timeouts, perf, soak]
sources: [src/space/scenario.cpp:Finish, src/space/scenario.cpp:Scenario_LoadTimedOut, src/space/scenario.cpp:ScenarioProc_Run, tests/scenarios/harness_load_timeout.cpp, tests/scenarios/perf_preload_cap4.cpp, "#2436", "#3893"]
paths: [src/space/scenario.cpp, tests/scenarios/harness_load_timeout.cpp, tests/scenarios/perf_preload_cap4.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 ec8041b1 kb-ci-gotchas-3893-n
status: draft
---
A scenario named perf/... or soak/... must record zero loading-screen timeouts: that is the invariant, and a violation turns a passing run into FAIL. In src/space/scenario.cpp:Finish, when the scenario name starts with perf/ or soak/ and Scenario_LoadTimedOut counted at least one screen, the harness adds the failing check 'every loading screen ended on readiness, not its timeout' to a run that would PASS; other names only record the loading_timeouts metric. The harness wall budget does not save it: ScenarioProc_Run allows the scenario timeout times WallFactor plus a grace, but RAYLIBGAME_LOAD_TIMEOUT_S bounds world loading on its own, so any bake a scenario triggers must finish inside the scenario's own load timeout; raising the harness limit does not help. tests/scenarios/harness_load_timeout.cpp pins the counting; perf/preload-cap4 sets the variable with headroom.

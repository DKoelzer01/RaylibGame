---
id: tools-and-ci.switch-timing-gates
title: RAYLIBGAME_TIMING_GATES=0 - timing checks report instead of failing
kind: switch
area: tools-and-ci
topics: [scenarios, env, timing, runner]
sources: [src/space/scenario.cpp:ScenarioCtx::timingLt, src/space/scenario.h, .github/workflows/selfhosted.yml, "#1034", "decisions.md 2026-11-29 (perf review)"]
paths: [src/space/scenario.cpp, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
Read with `getenv` and `atoi` in `scenario.cpp:ScenarioCtx::timingLt`. **Default: gates on.** They are off only when
the variable is set and its number is 0 (so `off` or `false` do **not** turn them off: this one is not an `EnvFlag`).

With gates on, `c.timingLt(name, value, bound)` is a check that fails the scenario when `value >= bound`. With
`RAYLIBGAME_TIMING_GATES=0` it records the value as a metric, adds a note "gate < bound not judged here", and passes.

Who sets it: the runner's scenario steps (`.github/workflows/selfhosted.yml`), because the runner shares its GPU and
CPU with other jobs. The PC leaves it unset: timing is judged there, in a quiet slot, on an `-O3` build (the PC is the
perf authority: decisions.md, perf review 2026-11-29).

For a spec: a wall-time bound in a scenario uses `timingLt`, never `lt`; a plain `lt` on a time fails on the loaded
runner.

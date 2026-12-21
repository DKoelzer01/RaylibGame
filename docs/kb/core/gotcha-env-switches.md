---
id: core.gotcha-env-switches
title: Env switches: a typo or a wrong value silently runs the default path
kind: gotcha
area: core
topics: [env, switches, ab-testing]
sources: [src/engine/envflag.h:EnvFlag, src/engine/envflag.h:EnvFlagOr, src/space/main.cpp:main, src/engine/glcaps.cpp:GL_Caps, src/engine/profiler.cpp, src/space/scenario.cpp, src/engine/jobsystem.cpp, src/space/magic.cpp:Magic_Enabled, src/engine/utils/cputhreads.h:CpuThreads, "docs/notes/incidents.md 2026-11-21", "#751", "#1778"]
paths: [src/engine/envflag.h, src/space/main.cpp, src/engine/utils/cputhreads.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: an A/B shows no difference, or a "GPU-only" test passes with the switch misspelt (incidents.md 2026-11-21).

Cause: `getenv` of a wrong name returns null and the default path runs, with no warning. And switches parse values
differently:
- `EnvFlag("X")` (envflag.h): off when unset, "", "0", "false", "off"; else on. `EnvFlagOr("X", def)`: unset or empty
  gives `def`. `RAYLIBGAME_MAGIC` is an `EnvFlagOr(..., true)`: on by default since #3792 (2026-12-11); "0"/"false"/"off" turn it off.
- First character only: `RAYLIBGAME_EROSION` (on unless it starts with `0`), `RAYLIBGAME_3D` (on only if it starts
  with `1`), `RAYLIBGAME_STALL_LOG` (on only if it starts with `1`; #1778: a frame over 100 ms prints its size and its 3 biggest zones once a second; it needs `RAYLIBGAME_PROFILE=1` too - zones are only recorded when the profiler is on)
- Exact string: `RAYLIBGAME_GL_LIMIT` must be `43`.
- By context: `RAYLIBGAME_PROFILE` is on in play only when it starts with `1`, on in a scenario unless it starts
  with `0`.
- Thread count: one derivation for every consumer - `CpuThreads()` (src/engine/utils/cputhreads.h) returns `hardware_concurrency()` capped by `RAYLIBGAME_CPU_THREADS`, minimum 1 (#4052); river passes read it (rivers.cpp). Under src/ the only direct `hardware_concurrency()` reads left are the `CpuThreads()` fallback and a scenario's "cores" metric (scenario.cpp).

What to do: look up the exact `getenv` / `EnvFlag` line (`code_grep`) before an A/B; in a scenario set it in `s.env`;
confirm from the log that it took effect. A new switch uses `EnvFlag`. More: `water.gotcha-env-flag-styles`.

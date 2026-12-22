---
id: tools-and-ci.contract-scenario-harness
title: CI and the scenario harness - the lines, exit codes and flags CI depends on
kind: contract
area: tools-and-ci
areas: [tools-and-ci, ui-ux]
topics: [scenarios, harness, ci, contract]
sources: [src/space/scenario.cpp:Finish, src/space/scenario.cpp:RunMany, src/space/scenario.cpp:Scenario_PrepareArgs, src/space/scenario.cpp:ResultsJson, tools/ci/mark_failures.sh, tools/ci/nogl_scenarios.sh, tools/ci/save_summary.sh, "#2137", "#2293"]
paths: [src/space/scenario.cpp, tools/ci/mark_failures.sh, tools/ci/nogl_scenarios.sh, tools/ci/save_summary.sh, tools/ci/ci_plan.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 6dab590d kb-tools-batch2
status: reviewed
---
The harness (`src/space/scenario.cpp`, owned by ui-ux) and the CI scripts (tools-and-ci) meet in text.

**The harness promises**
- One result line per scenario from `scenario.cpp:Finish`:
  `scenario: NAME -> VERDICT[: reason] (N checks, F failed; S s sim, W s wall)`. Every reader matches
  `scenario: NAME -> FAIL|TIMEOUT|ERROR`.
- A selection that starts `tag:`, is `all`, or matches more than one scenario goes through `scenario.cpp:RunMany`:
  one child process each, `scenario: === NAME` before it and `scenario: === NAME PASS|SKIP|FAIL in T s` after it
  (T: whole seconds of process wall time, loading included). `mark_failures.sh --verdict` reads the FAIL form. The
  children inherit stdout, so one log holds every line. A child that crashes or is ended before `Finish` leaves only
  the `===` line, no result line. W is the line's last number: the self-hosted parts step ranks its slowest scenarios
  by it (`selfhosted.yml`, #4058).
- A `results.json` per scenario under `--scenario-out DIR`, one key per line, with at least `scenario`, `verdict`,
  `reason`, `wall_seconds`, `started`; `verdict` reads `RUNNING` until the scenario ends. `RunMany` adds a combined
  file with a `"runs": [` array; a child that left no file is recorded as TIMEOUT or ERROR.
- Exit code: non-zero when any selected scenario ends neither PASS nor SKIP (#2137); 2 when no scenario
  matches; the watchdog ends a hung run with exit 3.
- Flags: `--scenario <name|tag:X|all|comma list>`, `--scenario-out`, `--scenario-no-record`, `--scenario-keep`,
  `--scenario-parity NAME [TICKS]`, and `--scenario-list [sel]`, which prints
  `name  sandbox|planet  seed N  timeout N s  tags a,b  file` per line.
- Environment: `RAYLIBGAME_SCENARIO_SKIP_FILE`, `RAYLIBGAME_SCENARIO_NO_RENDER`, `RAYLIBGAME_TIMING_GATES`,
  `RAYLIBGAME_BAKE_MUST_HIT`, `RAYLIBGAME_SCENARIO_SEED`, `RAYLIBGAME_SCENARIO_SELFTEST_FAIL` (the
  `harness/exit-code` scenario).
- Source shape the scripts grep in `tests/scenarios/*.cpp`: `SCENARIO("area/name")` and `s.tags = {"a", "b"}`.

**CI promises**
- It judges only from those lines, `results.json` and exit codes, never from check details; a scenario runs in
  exactly one runner step and has an owner (static checks 5 and 9).

**Changing the contract:** a PR that rewords a result line, renames a flag, changes `results.json` or the tags
syntax updates `tools/ci/mark_failures.sh`, its tests, `tools/ci/nogl_scenarios.sh`, `tools/ci/save_summary.sh`,
`tools/ci/ci_plan.sh`, `tools/ci/static_checks.sh` (check 5) and the patterns in `tools/ci/known_failures.txt` in the
same PR, and both areas review it.

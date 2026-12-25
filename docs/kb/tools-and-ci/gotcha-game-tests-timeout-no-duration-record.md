---
id: tools-and-ci.gotcha-game-tests-timeout-no-duration-record
title: "A game_tests timeout: per-test times are in the self-hosted step output, and a killed hosted run has no XML"
kind: gotcha
area: tools-and-ci
topics: [ci, selfhosted, game_tests, timeouts, ci_summary]
sources: [tools/ci/unit_tests.sh, .github/workflows/selfhosted.yml, .github/workflows/pr-checks.yml, tools/ci/save_summary.sh, docs/notes/testing.md, "#4510", "#5377", "#5367"]
paths: [tools/ci/unit_tests.sh, .github/workflows/selfhosted.yml, .github/workflows/pr-checks.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-23 62047a66 unitsplit
status: draft
---
**Self-hosted** (`package` job of selfhosted.yml, not on the affected tier): nine steps of `tools/ci/unit_tests.sh`: `rest1` (`Ipbf*`), `rest2` (`Fluid*`, `StructShell`), `rest3` (all other non-`Swe*`, non-`S0*`), `s0a` (`S0Sites.*`), `s0b` (all other `S0*` suites), `swe1` to `swe3` (the `Swe*` suites named in the script) and `swe4` (all other `Swe*`), each `timeout 840` seconds inside `timeout-minutes: 15`. All but `rest1` also run after a red earlier step, not after a failed build or a cancel. The step output prints load, cores, CPU quota and test counts, then the 10 slowest passed tests; on exit 124 also the last test started. The full log is `$RUN/game_tests-<part>.log` on the runner; the job does not upload it, and saves no run summary, so `ci_summary` has no unit-test times.

**Hosted** (pr-checks.yml): the `linux-tests` job runs the suite in three parts (`tools/ci/windows_unit_tests.sh`, #6126; step limit 25 min, job limit 30 min); on Windows the `windows-tests` job runs the suite in three parts (`tools/ci/windows_unit_tests.sh`, #5961; step limit 25 min, job limit 30 min). All use `--gtest_output=xml`; artifacts `game-tests-xml-linux-1` / `-2` / `-3` and `game-tests-xml-windows-1` / `-2` / `-3` (3 days) hold per-test times of the blocking run (tests in `tools/ci/known_gtest_failures.txt` excluded). A killed or timed-out binary writes no XML.

**Do:** on a self-hosted timeout read the step output (load against cores, slowest tests); take a baseline from a green run's hosted XML. `docs/notes/testing.md` says "the suite stays under 30 s": do not use it as the CI baseline.

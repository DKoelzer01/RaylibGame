---
id: tools-and-ci.test-map-tooling
title: Tests that guard the tooling - which file tests which script, and where it runs
kind: test-map
area: tools-and-ci
topics: [tests, hooks, ci-scripts, self-tests]
sources: [tools/ci/static_checks.sh, tools/ci/mark_failures.tests.sh, tools/ci/known_list.tests.sh, .claude/hooks/machine-guard.tests.ps1, .claude/hooks/stop-guard.tests.ps1, .claude/hooks/lookup-gate.tests.ps1, tools/mergebot/test_mergebot.py, tests/scenarios/harness_exit_code.cpp, src/space/scenario.cpp]
paths: [tools/ci/mark_failures.tests.sh, .claude/hooks/machine-guard.tests.ps1, .claude/hooks/stop-guard.tests.ps1, tools/mergebot/test_mergebot.py, tests/scenarios/harness_exit_code.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
| Test | Guards | Runs in CI? |
|---|---|---|
| `tools/ci/mark_failures.tests.sh` | the known/NEW marks and every `--verdict` rule | yes: static check 13 |
| `tools/ci/test_engine_boundary.sh` | `engine_boundary.sh` | yes: static check 14 |
| `tools/ci/test_asset_budgets.sh` | `asset_budgets.sh` | no: no caller found in the workflows or `tools/ci` |
| `tools/ci/test_scenario_owners.sh` | `scenario_owners.sh` | no: no caller found in the workflows or `tools/ci` |
| `tools/ci/known_list.tests.sh` | the merge of checkout and staging lists, `(nogl only)` | no: no caller found in the workflows or `tools/ci` |
| `.claude/hooks/machine-guard.tests.ps1` | `Get-MachineGuardKind`, `Select-MgBusyRuns` | no: run by hand with PowerShell |
| `.claude/hooks/stop-guard.tests.ps1` | the phrase lists, the queue half, the cap | no |
| `.claude/hooks/lookup-gate.tests.ps1` | what the lookup gate denies and allows | no |
| `tools/mergebot/test_mergebot.py` | the bot's decisions | no: the PC has no Python; it runs on deweyserver |
| `tools/coord/cycle_session.tests.sh`, `blocked_alert.tests.sh` | the coordination scripts | no |
| `tools/llm-bench/test_*.py`, `tools/llm-bench/bin/test_*.py` | the llm-bench Python tools | no: run from the repo root, `python3 tools/llm-bench/test_embedder_ab.py [Class.test_name ...]` |
| `tools/testrun.sh selftest` | testrun's exit codes | no |
| scenario `harness/exit-code` | a failed single-name scenario exits non-zero (#2137) | yes: null-GL shard 1, forced to fail |
| unit tests `ScenarioVerdict.FailedChecksAreNamed`, `Scenario.ReplaceFileOverwrites` (in `src/space/scenario.cpp`) | the harness's result line and file replace | yes: `game_tests` |

For llm-bench, the directory name has a hyphen, so `python3 -m unittest tools.llm-bench...` does not work: run the file.

"No caller found": searched `.github/`, `tools/ci/*.sh`, `tools/*.sh` and `.claude/skills`. Run these by hand.

What this means for a change:
- A hook change is proven by its `.tests.ps1` run by hand; say so in the PR and paste the pass count. CI will not
  catch a broken hook.
- A change to `mark_failures.sh`, `known_list.sh` or a static check adds a case to its test file in the same PR.
- A workflow change has no test: use actionlint and one dispatched run on the branch as evidence (not a local
  `ci_plan.sh` run: `tools-and-ci.gotcha-shallow-fetch-in-shared-repo`).

---
id: tools-and-ci.ci-files-map
title: tools/ci - scripts and data files, by job
kind: filemap
area: tools-and-ci
topics: [ci, files, scripts, data]
sources: [tools/ci/static_checks.sh, tools/ci/ci_plan.sh, tools/ci/mark_failures.sh, tools/ci/perf_budgets.sh, tools/ci/bisect_scenario.sh, tools/ci/save_summary.sh, tools/ci/deweyserver-update-server.sh, docs/ci-deweyserver.md]
paths: [tools/ci/ci_plan.sh, tools/ci/static_checks.sh, tools/ci/mark_failures.sh, tools/ci/scenario_map.txt, tools/ci/scenario_owners.txt, tools/ci/perf_budgets.txt, tools/ci/protocol_reservations.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
**Planning a runner run:** `ci_plan.sh` (tier and scenarios), `scenario_map.txt` (changed path to scenarios),
`gpu_changes.sh` (does the diff need the GPU check), `nightly_scenarios.txt` (full-tier-only names and the
quarantine).

**On the runner:** `selfhosted_env.sh` (slot and paths), `gpu_lock.sh`, `compile_slot.sh`, `wait_load.sh`,
`lfs_models.sh` (pulls `.glb` models through a shared LFS cache; never fails the job, #2882), `fetch_deps.sh`.

**Judging:** `mark_failures.sh` (+ `mark_failures.tests.sh`), `known_list.sh` (+ `known_list.tests.sh`),
`quarantine_list.sh`, `known_failures.txt`, `regression_summary.sh`, `save_summary.sh` (the saved summary per run).

**Hosted null-GL shards:** `nogl_scenarios.sh`, `nogl_exclude.txt`.

**Static checks:** `static_checks.sh` and its parts `reservation_clash.sh`, `scenario_owners.sh` (+
`test_scenario_owners.sh`), `wall_clock_check.sh`, `asset_budgets.sh` (+ `test_asset_budgets.sh`),
`engine_boundary.sh` (+ `test_engine_boundary.sh`); data `protocol_reservations.txt`, `scenario_owners.txt`,
`sim_integer_files.txt`, `asset_budgets.txt`, `render_origin_baseline.txt`.

**Before review:** `prereview.sh`.

**Perf:** `perf_budgets.sh`, `perf_budgets.txt` (NVIDIA runner limits) and `perf_budgets_intel.txt` (Intel, uncalibrated;
the file is picked by GPU vendor, #3568) (report-only: `PERF_BUDGETS_ENFORCE` is `0` in
the workflow; a limit of 0 is not judged), `perf_baseline_pc.txt` (read by `tools/perf_check.sh`, the PC's check,
which needs a quiet slot and an `-O3` build).

**Finding a breaking commit:** `bisect_scenario.sh <scenario> <good> <bad>` (`--dry` prints the plan); each step is a
sandbox build and run.

**Server deploy (not live):** `deweyserver-update-server.sh` runs on the host and fetches the newest
`raylibgame-server-linux-x86_64` artifact for the game-server egg; `docs/ci-deweyserver.md` says nothing there is
deployed without the user's OK.

**Outside tools/ci but part of CI:** `tools/build_linux.sh`, `tools/test_server.sh`, `tools/test_join.sh`,
`tools/regression.sh`, `tools/regression_known.txt`, `tools/regression_costs.txt`,
`.claude/skills/runner-check/scripts/runner_check.sh`.

`scenario_owners.txt` format: `<regex on the scenario name> | <owner>`, first match wins; every new scenario prefix
needs a line (static check 9).

Conventions: every script states its usage and issue in the header; `.sh` files are LF; a script that changes a
verdict has a `*.tests.sh` next to it.

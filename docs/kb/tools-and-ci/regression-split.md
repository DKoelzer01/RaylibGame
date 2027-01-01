---
id: tools-and-ci.regression-split
title: The regression (tools/regression.sh) - headless half on the runner, local half on the PC
kind: subsystem
area: tools-and-ci
topics: [regression, runner, tests, shards]
sources: [tools/regression.sh, tools/regression_known.txt, tools/regression_costs.txt, tools/ci/regression_summary.sh, .github/workflows/selfhosted.yml, .github/CI.md, docs/notes/testing.md, "#1028", "#2690", "#2694", "#3902"]
paths: [tools/regression.sh, tools/regression_known.txt, tools/regression_costs.txt, tools/ci/regression_summary.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2bb2ac99 kb-tools-ci-cards-inv
status: draft
---
`tools/regression.sh <set> [--only headless|local] [--list] [--shard I/N]` runs the old bench-flag tests
(`--test-*`), one after another. Sets: `planet`, `eroded`, `space`, `multiplayer`, `all`. Each test line in the script
is marked for one half (#1028):
- **headless**: asserts on numbers only; runs on the deweyserver runner.
- **local**: needs a real display, real-time rates or the PC's GPU; runs on the PC under the machine slot.
`--list` prints the selection without running. The script has 80 headless (`H`) and 34 local (`L`) test lines over all sets (counted 2026-12-04);
`.github/CI.md`'s 71 and 30, and its times (about 85 min on the PC, 2.5 h on the runner; 30 min local), are older.

**On the runner:** the `regression` job runs 4 shards, `tools/regression.sh $set --only headless --shard N/4`, 90 min
limit each, for the sets in the `regression_sets` input (default `planet multiplayer`). It runs on the weekly Thursday
cron `0 5 * * 4` (#3902; selfhosted.yml:865, whose comment says "the weekly run, or regression=headless") or when a
dispatch passes `regression=headless`. The shard step runs with `max-parallel: 2` on any schedule run and 1 otherwise
(selfhosted.yml:870, `github.event_name == 'schedule' && 2 || 1`). A weekly shard that would start between 13:00 and
23:00 UTC is skipped (#2690: the day belongs to PR runs) - but comment and code disagree on that window: the comment
(selfhosted.yml:860-861) says a shard that would start after 13:00 UTC (07:00 CST) is skipped, while the step's test is
`h >= 13 && h < 23` (selfhosted.yml:877-884, so 13:00-23:00 UTC, 07:00-17:00 CST); `tools/regression.sh` decides no
skip, only the shard share. Shards are balanced by `tools/regression_costs.txt` (seconds per test; 90 s when unlisted, #2694). Results: `regression_summary.sh` marks
failures against `tools/regression_known.txt` (lines `<test flags> | #<issue>`); the log is the artifact
`regression-headless-log-N`, kept 14 days.

**On the PC:** `tools/regression.sh planet` (or `--only local`) under a `regression` slot hold, which may exceed 15
minutes. Environment: `EXE` (the binary), `SNAPSHOT=1`, `RUNDIR`, `GNS=1` with `EXE_GNS`.

**When:** one full run, after all fixes are in and the PRs are merge-ready; never between fix rounds (CLAUDE.md). New
tests are scenarios, not new `--test-` lines; this script is the legacy suite.

`tools/regression_known.txt` today: `--test-persist 100000` (#943), `--test-progression` (#372, flaky),
`--test-animals` (#373, flaky), each with `--seed 42 --bench 3` (titles not looked up).

Do not: add `--regression` to a runner dispatch unless the coordinator asks (about 1 h of runner time); run the
headless half on the PC while the runner can.

**Gotcha: the 80 min step limit cuts a shard before the 90 min job limit** (checked 2026-12-22 f2a87f10). The `tools/regression.sh --only headless --shard` step in selfhosted.yml has `timeout-minutes: 80`; its 1200 s GPU-lock waits count against it. A shard that runs longer is killed mid-test: the summary step still runs and says the run was cut off, the unfinished test is counted as failed with "no verdict" and `?` seconds (`tools/ci/regression_summary.sh`), later tests are absent, and the job fails with "the regression did not finish". The per-test `timeout 1200` in `run` (tools/regression.sh) only catches one hung test. All shards check out the plan job's sha (#4799).

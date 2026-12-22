---
id: tools-and-ci.contract-run-summaries
title: The saved run summary - what the runner writes for the MCP tools and the merge bot
kind: contract
area: tools-and-ci
areas: [tools-and-ci, infrastructure]
topics: [runner, summaries, mcp, mergebot]
sources: [tools/ci/save_summary.sh, tools/mergebot/mergebot.py:ci_known_ok, tools/mergebot/mergebot.py:judge_batch, .github/workflows/selfhosted.yml, "#1476", "#2293"]
paths: [tools/ci/save_summary.sh, tools/mergebot/mergebot.py]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
**Tools and CI writes** (`tools/ci/save_summary.sh <job>`, near the end of the GPU and regression jobs):
`$RUNNER_WORKSPACE/ci-persist/summaries/<run id>/<job>/` with
- `meta.json`: keys `run`, `attempt`, `job`, `branch`, `sha`, `event`, `saved`. No tier and no conclusion.
- `known_failures.txt`: the list as that run saw it.
- `scenarios.tsv`: six tab-separated columns: name, verdict, wall seconds, started, reason (cut at 300 characters), host load
  (`stamp.host_load` of `results.json`; empty when null or missing).
  One row per scenario `results.json`; a combined list-run file is skipped.
- `fail_lines.txt`: the `-> FAIL` and `=== ` lines of the run's logs (cut at 400 characters), plus synthetic lines:
  `scenario: X -> FAIL: still RUNNING...` and `step: <log> -> FAIL: did not finish, its step's timeout ended it ...`
  (#2293).
  A part the step timeout ended (its rc file still says "started") emits ONE `step:` line whose detail says how many of the
  planned scenarios ran, how many were left RUNNING killed mid-run by the step timeout, and that the rest never ran.
  The names of that part's RUNNING scenarios go to a temporary `.grouped-names` file and get NO standalone
  `scenario: X -> FAIL: still RUNNING` line; a standalone still-RUNNING line is emitted only for a part that finished
  normally (a real hang). Before this grouping (#4058) one step-timeout cascade showed up as dozens of NEW lines in
  ci_summary - one per RUNNING results.json plus one per unfinished part - none matching known_failures.txt.
  Triage rule: read the `step:` lines first; they say how many of the planned scenarios ran, and the grouped RUNNING
  names are the same deaths, not extra failures.
  Cross-reference `tools-and-ci.gotcha-awk-nr-fnr-empty-first-file`: the name-file match uses FILENAME, not the
  NR == FNR idiom, because with an empty grouped file that idiom swallows scenarios.tsv.
- `regression-summary-*.md` for the regression job.
Only files newer than the job's slot lock are read, so a reused run folder adds nothing. Summaries are kept 30 days.
The script never fails the job.

**Infrastructure serves them:** the MCP tools `ci_summary(run|branch)`, `scenario_history(name)` and
`runner_digest(hours)` read this folder; the merge bot's container mounts it read-only as `/ci` and reads
`/ci/*/<run>/*`: `meta.json`, `known_failures.txt`, `fail_lines.txt`, and from `scenarios.tsv` the columns 1 (name),
2 (verdict) and 4 (started). See `infrastructure.overview` and `infrastructure.mcp-deploy`.

**Promises**
- Tools and CI: the file names, keys and column order are stable; append columns, never reorder. A format change
  ships with the MCP and bot change, agreed with Infrastructure first, because both are deployed apart from the
  repository.
- Tools and CI: the summary step runs when the job is red (`!cancelled()`), and lists steps that failed without a
  scenario line.
- Infrastructure: readers treat a missing summary as "not saved yet", not as a pass (the bot waits a cycle).

For a session: `ci_summary` is the first read of any run; the artifact `selfhosted-test-results` (7 days) is for the
detail a summary lacks.

---
id: tools-and-ci.failure-marking
title: How a runner run is judged - mark_failures.sh, known or NEW, the verdict
kind: subsystem
area: tools-and-ci
topics: [ci, runner, known-failures, verdict]
sources: [tools/ci/mark_failures.sh, tools/ci/known_list.sh, tools/ci/quarantine_list.sh, tools/ci/save_summary.sh, .github/workflows/selfhosted.yml, "#1479", "#2120", "#2293", "#2468", "#2724"]
paths: [tools/ci/mark_failures.sh, tools/ci/known_list.sh, tools/ci/quarantine_list.sh, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: [tools-and-ci.gotcha-run-folder-leftovers]
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
The GPU job's step "Failures, known or NEW" runs
`tools/ci/mark_failures.sh --verdict "$RUN" <logs and folders>`. It does two things.

**Labels.** Every distinct line containing `-> FAIL` in the given logs (not the `=== ` lines; cut at 220 characters), plus one synthetic line per `results.json`
whose verdict is still `RUNNING`, is marked `known #N` when it matches the extended regex of a known line, else `NEW`.
The list comes from `tools/ci/known_list.sh`: this checkout's `known_failures.txt`, plus `origin/staging`'s copy, plus
the quarantine lines from `quarantine_list.sh`; lines whose note ends `(nogl only)` are left out. The counts go to the
job summary and to `$GITHUB_OUTPUT` as `new` and `known`.

**Verdict** (exit 1 = the job is red). Counted as NEW:
- a scenario with a `scenario: === NAME FAIL in` line whose result line (`scenario: NAME -> FAIL|TIMEOUT|ERROR`)
  matches no known line, or which printed no result line at all (a crash);
- a scenario still `RUNNING` with no known line;
- a step whose `rc-*.txt` still says `started` (its timeout ended it);
- a step that exited non-zero while its log lists no failed scenario (the run broke);
- for `join-logs/join.log`: a `-> FAIL` line with no known line, or a non-zero exit with no FAIL line;
- a missing scenario log, unless every `results.json` of that part says PASS and none of the planned count is missing.

**The rc files.** Each scenario step writes `rc-<part>.txt` in the run folder: `<log name> started [planned]` first,
then `<log name> <exit code> [planned]` when it ends.

**Gotcha: the run folder outlives jobs (#2706).** `$RUN` is `ci-persist/slotN/run`, kept between jobs. A PR run once
landed in a slot after a full run, found that run's `rc-*.txt` with non-zero codes and no logs, and went red with every
scenario passing. The "Run folder" step now deletes `rc-*.txt` and old logs first. Any new file a step writes for the
verdict must be deleted there too; never assume `$RUN` is clean, or warm.

**After the verdict** `tools/ci/save_summary.sh` writes `meta.json`, `known_failures.txt`, `scenarios.tsv` and
`fail_lines.txt` to `ci-persist/summaries/<run id>/<job>/` for the MCP tools and the merge bot
(`tools-and-ci.contract-run-summaries`).

The `passed` job counts a red GPU job as passed when its outputs say `new` is 0 and `known` is not 0.

The script has tests (`tools/ci/mark_failures.tests.sh`), run by static check 13. Change both together.

Do not: judge a run from the step colours (the scenario steps are `continue-on-error`); re-diagnose a known line (read
its issue); read raw runner logs when `ci_summary(run)` answers.

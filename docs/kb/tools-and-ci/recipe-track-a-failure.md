---
id: tools-and-ci.recipe-track-a-failure
title: A runner scenario is red - known line, quarantine, or fix
kind: recipe
area: tools-and-ci
topics: [known-failures, quarantine, flaky, triage]
sources: [tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt, tools/ci/static_checks.sh, tools/ci/scenario_owners.txt, .github/CI.md, .claude/skills/runner-check/SKILL.md, "#1479", "#2328", "#2469"]
paths: [tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
1. **Is it already tracked?** `ci_summary(run=<id>)` marks each failure known (with its issue) or NEW. Known: stop,
   read the issue, do not re-diagnose.
2. **Is it yours?** The owner is the first matching line of `tools/ci/scenario_owners.txt`. Not yours: file or find
   the issue, tell the owner once, go on.
3. **Is it a flake or a real failure?** `scenario_history(name)` gives recent results and the pass rate on the base
   branch. Check runner load before calling a timeout a failure (`tools-and-ci.runner-slots-and-locks`).
4. **Real and caused by your PR:** fix it. A PR does not add a known line for its own regression.
5. **Real, not from your PR, not fixable now:** file an issue (search first), then add to
   `tools/ci/known_failures.txt`:
   `scenario: <name> -> FAIL.*<a stable part of the reason> | #<issue> | [<owner>, until <date>] <note>`
   - the date at most 7 days ahead (`until never` only for a by-design baseline, with the user's or the area's
     ruling in the issue);
   - no `|` in the regex; keep the pattern narrow enough that a different failure of the same scenario stays NEW;
   - end the note with `(nogl only)` when it fails only in the hosted shards.
6. **A flake (passes under 90% of recent runs):** add it to the quarantine section of
   `tools/ci/nightly_scenarios.txt`: `<name>   # [<owner>, until <date>] #<issue> <why>`, at most 14 days ahead. It
   leaves the PR tiers and the hosted shards; the nightly still runs it. Take the line out once the fix is in and it
   passed 5 runs in a row.
7. **Run `bash tools/ci/static_checks.sh origin/staging`** (checks 8 and 10 validate both formats).
8. **When the date passes:** the check warns. Renew with a reason in the issue, or fix. The owner does this, not
   whoever sees the warning.

The list on staging counts for every branch (`known_list.sh` merges it in), so a known line merged to staging turns
other PRs' runs green at once, and a stale line on your branch does no harm.

Do not: add a line to get your own PR green; widen an existing pattern; quarantine a scenario that fails every time
(that is a real failure: step 5); delete another area's line without its issue being closed.

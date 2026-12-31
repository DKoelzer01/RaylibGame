---
id: tools-and-ci.known-failures-and-quarantine
title: known_failures.txt and the quarantine list - formats, expiry, who reads them
kind: subsystem
area: tools-and-ci
topics: [ci, known-failures, quarantine, flaky]
sources: [docs/notes/incidents.md, "#1491", tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt, tools/ci/known_list.sh, tools/ci/quarantine_list.sh, tools/ci/static_checks.sh, tools/ci/nogl_exclude.txt, "#1479", "#2123", "#2328", "#2469", tools/ci/sanitizer_run.sh, "kb proposal #1909"]
paths: [tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt, tools/ci/known_list.sh, tools/ci/quarantine_list.sh, tools/ci/nogl_exclude.txt, tools/ci/sanitizer_run.sh]
confidence: code-verified
supersedes: [tools-and-ci.invariant-no-pipe-in-known-pattern]
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
Three files say "this failure is tracked"; each has one job.

**`tools/ci/known_failures.txt`** (the one known list, #2469). A line is
`<extended regex> | #<issue> | [<owner>, until <YYYY-MM-DD>] <note>`.
- The regex is matched against the failure line, e.g. `scenario: fluid/flow -> FAIL: 1 of 3 checks failed: ...`.
- Owners (static check 8's list): L&G, Water, UI/UX, Progression, Space, Art, Tools, Coordinator.
- `until` is at most 7 days ahead, or `until never` for a baseline kept by design. Static check 8 makes a missing tag
  or a later date an error and an expired date a warning.
- A note ending `(nogl only)` makes the line count only for the hosted null-GL shards; the runner ignores it.
- **Invariant: no `|` inside the regex.** The line is split at `|`, so an alternation `(a|b)` cuts the pattern: it never
  matches and the failure shows as NEW (incident 2026-11-21, #1491). Write two lines. Classes (`[FTE][A-Z]+`) and `.*`
  are fine. (`scenario_map.txt` and `scenario_owners.txt` split at the last ` | `, so alternation is allowed there.)
- `tools/ci/known_list.sh` also takes `KNOWN_FAILURES_REF` (another ref's copy) and `KNOWN_FAILURES_LOCAL_ONLY=1`.

**The quarantine section of `tools/ci/nightly_scenarios.txt`** (#2328). A line is
`<scenario>   # [<owner>, until <YYYY-MM-DD>] #<issue> <why>`, the date at most 14 days ahead (static check 10). A
quarantined scenario is skipped by the batch and affected tiers and by the null-GL shards; the full tier still runs it
and `quarantine_list.sh` turns the line into a known line (`scenario: NAME -> [FTE][A-Z]+`), so its failure is not red.
The file's header says to quarantine a scenario that passes under 90% of recent runs and to take the line out after
the fix and 5 passes in a row. The other lines of the file (a name, then `# seconds`)
are the slow scenarios and twins that only the full tier runs.

**`tools/ci/nogl_exclude.txt`**: sandbox scenarios that cannot pass without a GPU; the null-GL shards skip them, the
runner still runs them.

**Who reads the known list:** `mark_failures.sh` and `nogl_scenarios.sh` through `known_list.sh` (checkout plus
`origin/staging`); the merge bot (the run's saved copy plus the base branch's current file,
`tools/mergebot/mergebot.py:ci_known_ok`); the MCP `ci_summary`.

Also reading `known_failures.txt`: `tools/ci/sanitizer_run.sh` (skips the lines whose pattern is a bare gtest `Suite.Name`).

**The bracket tag** (checked 2026-12-22 f2a87f10): of the scripts in `tools/`, static check 8 is the one that parses `[<owner>, until <date>]`; `mark_failures.sh`, `mergebot.py` and `sanitizer_run.sh` match with the pattern column only, and `known_list.sh` looks only for the `(nogl only)` suffix. A new field inside the brackets fails check 8 until its regex is changed. How the MCP `ci_summary` reads the note is not visible from the repo.

**Which file for what:** a flake goes to quarantine, not to `known_failures.txt`; a tracked real failure or a
by-design baseline goes to `known_failures.txt` with its issue; a scenario that needs the GPU path goes to
`nogl_exclude.txt`.

Do not: add a line without an issue; set a date further out than the limit (the static check fails the PR); leave a
line after its issue is fixed.

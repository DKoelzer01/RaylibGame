---
id: tools-and-ci.state
title: Tools and CI - where the area stands on 2026-12-04
kind: state
area: tools-and-ci
topics: [state, open-issues, queue]
sources: [docs/queues/tools-and-ci.txt, tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt, build/session-handoff.md (Tools and CI, 2026-12-01), "#2469", "#2297", "#2706", "#2720", "#2976"]
paths: [docs/queues/tools-and-ci.txt, tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
Dated 2026-12-04, staging b86e3ffe. Issue states were read with `gh` that day; this card ages fast.

**In force**
- The global `stop-all-work` flag exists as a mechanism (#2966, global stop-all-work flag: open, fixed in open PR);
  the Infrastructure handoff says topic sessions stay parked until the user lifts it (unverified).
- The session waker and watcher were removed the same day (#2994, closed; PR #2997): topic work moves to on-demand
  sessions. A parked topic session is woken only for one named task (CLAUDE.md, "resume requests").
- A process freeze with one process batch a day (#2469, process tier 2 and 3: open; what it waits on was not checked).
- The merge train is reported on in the deployed bot (unverified; #2297, merge-train trial for staging: open).

**The queue** (`docs/queues/tools-and-ci.txt`, first is next): #2560 (stop hook: make the guard queue-based), #2374
(in-depth CI and test review), #2469, #2545 (prereview warns mixed line endings on binary .glb), the flaky runner
rows #2423, #2321, #2497, #2422, then #2455 (engine editor v1). The restart marker of #2560 is already in the stop
guard; the issue is still open.

**Open problems**
- Runner load: #2706 (the runners run about 24 h a day, mostly red: open) and #2720 (test_join fails on every run:
  open, fixed in open PR).
- Merge bot: #2542 (merges runner-evidence PRs before their run finishes), #2241 (loops on UNSTABLE PRs), #2332
  (move its code into the repository and review it): all open, though the repository copy carries fixes
  for the first two. Whether the deployed bot matches the repository file is unverified.
- Stale ladder references in hooks, the merge-pr skill and CI docs: #2976, open.
- Closing keywords: the body guard, CLAUDE.md and GitHub's default branch disagree
  (`tools-and-ci.gotcha-closing-keywords`); no issue found for the conflict itself.
- `.github/CI.md` and comments in `selfhosted.yml` and `ci_plan.sh` still describe a 4-hour batch cron; the workflow
  has only the nightly (#2315, open, fixed in open PR).
- `tools/ci/ci_plan.sh` fetches with `--depth=300` and no is-shallow test; no issue found
  (`tools-and-ci.gotcha-shallow-fetch-in-shared-repo`).
- Repository text about the runner is stale: it names an RTX 2080 SUPER and three runners; the host has two runners
  and an RTX 3070 Ti plus an RTX 5060 Ti (`tools-and-ci.runner-slots-and-locks`). No issue found for the cleanup.
- `tools/coord/waker-prompt.md` is an orphan left by the waker removal (PR #2997, remove the session waker and
  watcher); nothing reads it.

**Known-failure lines past their date** on staging: `factory/large-boiler` (#2508), `perf/creatures-crowd` (#2586),
`creatures/arena-scavenger` (#2601), all until 2026-12-03; the join creature lines (#1421) end 2026-12-05, the join failure lines (#2720) 2026-12-07. Nine
scenarios are quarantined until 2026-12-12 (`tools/ci/nightly_scenarios.txt`).

**Not started:** the editor (design only).

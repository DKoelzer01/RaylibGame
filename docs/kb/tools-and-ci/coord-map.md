---
id: tools-and-ci.coord-map
title: tools/coord - the coordinator's scripts
kind: filemap
area: tools-and-ci
topics: [coordination, scripts, disk, board]
sources: [tools/coord/cycle_session.sh, tools/coord/disk_sweep.sh, tools/coord/pr_sweep.sh, tools/coord/blocked_alert.sh, tools/coord/watch.sh, tools/coord/board.sh, "#582", "#2065", "#2467", "#2469", "#2951"]
paths: [tools/coord/cycle_session.sh, tools/coord/disk_sweep.sh, tools/coord/pr_sweep.sh, tools/coord/blocked_alert.sh, tools/coord/watch.sh, tools/coord/board.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
Scripts the coordinator runs on the PC. A feature session uses only `cycle_session.sh self`.

| File | Use |
|---|---|
| `cycle_session.sh` | context check and restarts: `tools-and-ci.session-queues-and-restarts` |
| `disk_sweep.sh [--do] [--pressure] [--no-worktrees]` | (#2065) lists, and with `--do` moves, scratch run folders under `build/` older than 2 days to `Z:\claude-media\agent-runs\<checkout>\`; removes unused `build/gns` and `build/o3`, old logs, merged clean worktrees. |
| `pr_sweep.sh [HOURS]` | (#2469) open PRs into staging, every check green, no `ready`, `wip` or `hold` label, last updated at least HOURS (default 6) ago; prints one line each, changes nothing |
| `blocked_alert.sh [--dry] [--install]` | (#2467) a desktop toast and a line in `build/blocked-alerts.log` when a session has sat on a permission prompt or an unanswered question for `BLOCKED_MINUTES` (default 10); `--install` schedules it every 5 minutes |
| `watch.sh [STATEFILE]` | (#2469) prints only on change: a `ready` PR's checks or merge state, a session over 250,000 tokens or idle or blocked 20 minutes, C: under 10 GB, a stuck "PR checks" run |
| `stuck_runs.sh` | (#5776) one line per "PR checks" run with a job queued 30 minutes while newer runs' jobs start or fewer than 30 jobs run; read-only, non-zero when `gh` fails; `watch.sh` calls it |
| `board.sh get|set|fill|new` | (#582) batched GraphQL for the project board; sessions use the MCP `board_set` and `board_get` |
| `merge-ready.sh` | merges ready PRs into staging in order, retargeting stacked ones first; stops at a conflict or a PR without `CI ok` (`NOCI=1` skips that gate) |
| `wait-run.sh`, `wait3.sh` | wait for a workflow run (60 min; non-zero unless it succeeded) or for `CI ok` on given PRs (25 min) |
| `delmerged.sh <branch>...` | deletes remote branches whose commits are all in `origin/staging` (`DRY=1` only reports) |
| `stackstep.sh <PR>` | merges one stacked PR: retarget, refresh the branch, wait for `CI ok`, merge |
| `protocheck.sh`, `jobtimes.sh` | print `kNetProtocol` on given remote branches; print the GPU job's runner and time window for given run ids |

Tests next to the scripts: `cycle_session.tests.sh`, `blocked_alert.tests.sh`, `stuck_runs.tests.sh` (run by hand).

Removed (#2994, PR #2997): `waker.ps1`, `waker.tests.ps1` and `tools/watcher/watcher.py`. `waker-prompt.md` is still in the
folder with nothing reading it; do not build on it. A session waiting on code_worker uses `tools/cw-wait.sh`.

Rules that apply to all of them: a wait loop has its own deadline; a script that reports a run's result must exit
non-zero when the run failed (`docs/notes/incidents.md`: `wait-run.sh` once exited 0 on a failed run); no
`gh project` (static check 3).

Do not: run `merge-ready.sh`, `delmerged.sh` or `disk_sweep.sh --do` from a feature session (merges and deletions are
the coordinator's).

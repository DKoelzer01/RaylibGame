---
id: tools-and-ci.merge-bot
title: The merge bot (mergebot.py) - what the ready label does
kind: subsystem
area: tools-and-ci
topics: [mergebot, merging, labels, ci]
sources: [tools/mergebot/mergebot.py:cycle, tools/mergebot/mergebot.py:release_auto_merge, tools/mergebot/mergebot.py:runner_state, tools/mergebot/mergebot.py:guard_evidence, tools/mergebot/mergebot.py:label_merged, tools/mergebot/mergebot.py:handle_stack, .github/CI.md, "#1744", "#2135", "#2241", "#2542", "#2951"]
paths: [tools/mergebot/mergebot.py, tools/mergebot/test_mergebot.py]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
`tools/mergebot/mergebot.py` runs on deweyserver as the service `mergebot` (deploy: `infrastructure.mcp-deploy`). It
never touches a checkout: it calls GitHub's API with its own token (`GITHUB_MERGE_TOKEN`) and reads the runner's saved
summaries. One cycle runs every `INTERVAL` seconds (default 120).

Per open PR, `mergebot.py:cycle` does this:
- **Base not managed** (`MANAGED` is `staging` and `ladder`; `PROTECTED` adds `develop` and `main`): a PR on a feature
  branch is a stack. `handle_stack` retargets it to the managed base once its base branch's own PR has merged there
  and the branch still sits at that merged head (or is deleted), then calls update-branch once so CI runs (#2135).
  PRs into `develop` or `main` are never touched.
- **Draft, or no `ready` label:** skipped, with one exception (#5983): auto-merge that the bot itself turned on
  (`release_auto_merge`, recorded in the bot's state under `automerged`) is turned off when `ready` is removed from a
  non-draft PR. Auto-merge a person turned on is not in that record and is left alone. This takes effect only once the
  bot is deployed; until then the repository copy is a hand copy and does not run.
- **`runner-evidence` label:** on a base that is not on the merge train the PR waits for a `selfhosted.yml` run on its
  head commit; `guard_evidence` turns auto-merge off again when it is on and that run has not passed (#2542).
  `runner_state` also accepts a run on an earlier head when every commit since is a merge of the base
  (`evidence_shas`, at most 12 commits back). A red run counts as passed when `ci_known_ok` finds every saved fail
  line in the run's known list or the base branch's current one. One more allowance, only for a PR that touches no
  `src/` or `resources/` file and only for `scenario: X -> FAIL` lines: X is "known-flaky" when it has at least
  `FLAKY_MIN` (5) results among its newest 20 on `FLAKY_BRANCHES` and passed **at least** `FLAKY_RATE` (0.6) of them,
  so the failure cannot be this PR's doing. A scenario that mostly fails is not excused this way.
- **Otherwise:** turns on GitHub auto-merge with the repository's merge method; GitHub merges when `CI ok` passes. If
  GitHub refuses because the PR is already clean, or unstable from a non-required check, the bot merges directly when
  `ci_ok_green` says `CI ok` succeeded on the head (#2241).
- **Red by-hand run** (#5559): while the newest `CI ok (manual)` verdict on the head is red (`manual_red`), the bot holds
  a `ready` PR and turns off its auto-merge if already on; drafts and PRs without `ready` are left alone (the
  auto-merge exception above still applies to the latter). GitHub does
  not require that check, so a merge can still slip in before the bot's next cycle.

Messages: `CI ok` failed, or a conflict (`mergeable_state` dirty), is posted to the board inbox once per head commit.
After a merge (PRs merged in the last 2 days, each once), `label_merged` labels every issue the PR names with a
closing keyword (`CLOSES_RE`: complete(s/d), fix, close or resolve forms before `#N`, in title or body) `fixed in open PR`, unless
the issue is closed, is a PR, has a tracking label or has sub-issues. See `tools-and-ci.gotcha-closing-keywords`
before writing that keyword. Notice routing (#4055): a board notice's recipient is `lane_owner(pr, task_lanes)` -
first the lanes of BOARD_DB `lane_tasks` rows whose `links` JSON links the PR (`task_lanes_for` reads
`SELECT lane, links FROM lane_tasks ORDER BY done IS NOT NULL, id DESC`, so open tasks come before done ones, newest
first; the shared to-do `tasks` table has no lane column). A task's `pr` link may be an int, a string such as `"4095"`
or `"#4035"`, or a pull URL ending in the number, and `links` may also carry a `prs` list; every number in each value
is collected (the last number of the string) and the PR number is matched against them, then `coordinator-N` from a `p1-`..`p4-` segment in the head branch name (at the start or after a `-`, e.g. `p2-122`, `delegate-p2-3893`),
else `"dewey"`. `board_post` logs its recipient (`-> <to>`) on both the live and the DRY_RUN line, so a misrouted
notice is traceable in the service log.

For a session this means: label `ready` only when tests and evidence are in; add `runner-evidence` and start the run
yourself when the proof is a runner scenario; fix and push when the inbox reports red or a conflict; never message the
coordinator "PR ready".

Environment: `REPO`, `GITHUB_MERGE_TOKEN`, `DRY_RUN`, `TRAIN`, `TRAIN_REVERT`, `TRAIN_BASES` (default `staging`),
`INTERVAL`, `CYCLES`, `STATE_FILE`, `BOARD_DB`, `FLAKY_RATE`, `FLAKY_MIN`, `FLAKY_BRANCHES` (default still
`staging,m84-integration`). The deployed values are in the server's compose file, not in the repository (the
extraction pass reported `DRY_RUN=0`, `TRAIN=1`, no `TRAIN_REVERT`; unverified).

Tests: `tools/mergebot/test_mergebot.py` (no CI job runs it). A change to the bot is deployed by Infrastructure with
the user's OK; the file in the repository is not what runs until then.

Do not: remove `ladder` from `MANAGED` as a cleanup (`docs/notes/decisions.md`, 2026-11-29: the bot's bases change
only with the user's OK; #2976 tracks the stale ladder references).

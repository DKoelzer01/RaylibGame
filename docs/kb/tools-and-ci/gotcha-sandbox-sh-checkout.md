---
id: tools-and-ci.gotcha-sandbox-sh-checkout
title: tools/sandbox.sh builds the HEAD of the checkout it runs from
kind: gotcha
area: tools-and-ci
topics: [sandbox, worktrees]
sources: ["tools/sandbox.sh"]
paths: [tools/sandbox.sh, tools/quiet.sh]
confidence: session-claim
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`tools/sandbox.sh` pushes the HEAD of the current working directory's checkout to a scratch ref (refs/sandbox/<branch>-<sha>). Run from a coordinator's worktree while a
subagent works in a nested worktree, it builds the coordinator's HEAD and says nothing about the nested branch. cd into the worktree that holds the commit first and
read the ref line it prints. Behind tools/quiet.sh a backgrounded run's task output is empty: read the log path it prints (build/logs/sandbox-*.log) for the PASSED count. (Unverified: from a session, script not re-read.)

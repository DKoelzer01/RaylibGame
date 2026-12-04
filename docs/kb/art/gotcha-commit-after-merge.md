---
id: art.gotcha-commit-after-merge
title: A commit pushed after its PR merged is lost, though the PR body still describes it
kind: gotcha
area: art
topics: [git, process, merge-bot]
sources: ["#2685", "PR #2678", "commit 6a1f7d34 on origin/art-2672-early-parts", "docs/notes/incidents.md 2026-11-30"]
paths: []
confidence: doc-derived
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
Symptom: an issue carries `fixed in open PR`, its PR is merged and the PR body describes the fix, yet staging does
not have it. Seen: #2685 (smoke from the wrong corner of a turned kiln). Its fix was committed to the branch of
PR #2678 at 16:38:04 UTC on 2026-11-30; the merge bot had merged the PR at 16:37:36. Nobody noticed for four days,
and the steam batch was built on the belief it was in.

Cause: a PR labelled `ready` merges the moment CI is green. A later push lands on a branch nothing merges, with no
error, and editing the PR body does not show it.

What to do: a fix found while a `ready` PR is open goes into its own branch and PR. Before writing "merged" for a
fix, check it: `git fetch origin staging`, then `git merge-base --is-ancestor <commit> origin/staging`, or look the
changed symbol up with `code_grep` on staging.

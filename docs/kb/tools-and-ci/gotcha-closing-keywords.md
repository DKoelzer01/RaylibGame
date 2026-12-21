---
id: tools-and-ci.gotcha-closing-keywords
title: "Fixes #N" in a PR closes the issue at the merge into staging, and fails the body guard
kind: gotcha
area: tools-and-ci
topics: [pr, issues, closing-keywords, mergebot]
sources: [.github/workflows/pr-body-guard.yml, tools/mergebot/mergebot.py:label_merged, CLAUDE.md#GitHub issues, "#2329", "#2951"]
paths: [.github/workflows/pr-body-guard.yml, tools/mergebot/mergebot.py, CLAUDE.md]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
**Symptom:** a PR that says `Fixes #N` gets a red check "No closing keywords"; at the merge #N closes, before develop.

**Cause:** three rules disagree.
- `.github/workflows/pr-body-guard.yml` (#2329) fails a PR into staging, develop or main with a close, fix or resolve
  form before `#N`; it wants `Issue #N` or `Refs #N`.
- CLAUDE.md and `mergebot.py:label_merged` (#2951) ask for `Fixes #N`: the bot labels only issues named that
  way `fixed in open PR`.
- The default branch is `staging` (`gh api`, 2026-12-04), so GitHub does close the issue at the merge. CLAUDE.md's
  "doesn't auto-close" is out of date.

The guard is not in `CI ok`: such a PR merges with the check red.

**What to do (ruled by the user 2026-12-04, #2986; decisions.md "Knowledge-card review rulings"):** a PR that completes an issue says `Completes #N` in its body, never Fixes/Closes/Resolves. GitHub does not close on `Completes`; the merge bot (`CLOSES_RE` matches complete(s/d)) labels the issue `fixed in open PR`; close it by hand once the fix reaches develop.


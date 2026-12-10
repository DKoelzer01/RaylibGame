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

**What to do:** no ruling yet (asked on #2986, 2026-12-04). `Fixes #N`: red check, issue closed early, labelled.
`Refs #N`: green, issue stays open, label it `fixed in open PR` by hand. Say which you chose; change neither file nor
CLAUDE.md without the user.

**Area recommendation (Tools and CI, not a ruling):** keep the guard, since it protects the rule that issues close in
develop; teach `CLOSES_RE` a word GitHub does not act on (`Completes #N`); correct the CLAUDE.md line to that word.

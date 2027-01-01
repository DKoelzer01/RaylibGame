---
id: tools-and-ci.recipe-static-check-throwaway-repo-test
title: Test one static_checks.sh check in a throwaway git repo
kind: recipe
area: tools-and-ci
topics: [static-checks, testing, ci]
sources: [tools/ci/static_checks.sh, tools/ci/test_kb_frontmatter.sh, "#4729"]
paths: [tools/ci/static_checks.sh, tools/ci/test_kb_frontmatter.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1c36ae1f kb-tools-batch3
status: draft
---
`static_checks.sh` changes to its own repo root (`dirname $0/../..`), so running the checkout's copy from another folder
still checks the real repo. `tools/ci/test_kb_frontmatter.sh` is the worked example.

1. `mktemp -d`; make `repo/tools/ci` and the folder the check scans; copy the real `static_checks.sh` into
   `repo/tools/ci/`. Remove the temp folder on exit with a `trap`.
2. `git init -q`, set `user.email` and `user.name`, commit an empty base, add the fixture files and commit them.
3. Run in the repo:
   `env BASH=bash STATIC_SKIP_SELFTESTS=1 GITHUB_STEP_SUMMARY=/dev/null bash tools/ci/static_checks.sh HEAD~1`
4. Judge only the `::error` and `::warning` lines naming your check (for example `static check 18`). The other helper
   scripts are absent, so unrelated checks fail and the exit code means nothing.

Run the whole script: do not awk-extract one check block and source it. That gave an error count with no matching
`::error` line (noted in the test's header).

A new self-test step in `static_checks.sh` whose test runs the script itself must be skipped when
`STATIC_SKIP_SELFTESTS=1`, or it recurses; the inner runs above set it.

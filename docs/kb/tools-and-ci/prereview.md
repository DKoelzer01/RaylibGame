---
id: tools-and-ci.prereview
title: prereview.sh - the mechanical check before the ready label
kind: recipe
area: tools-and-ci
topics: [prereview, review, pr, static-checks]
sources: [tools/ci/prereview.sh, tools/ci/static_checks.sh, docs/notes/testing.md, CLAUDE.md#Testing, "#1877", "#2545"]
paths: [tools/ci/prereview.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
Run `tools/ci/prereview.sh` before asking for review or labelling a PR `ready`.

**Usage:** `tools/ci/prereview.sh [BASE] [--files a,b,dir/,*.glob] [--max-lines N] [--committed]`
- `BASE` defaults to `origin/staging`; the diff is taken from the merge base.
- `--files` states the scope you intended; any changed file outside it is a blocker.
- `--max-lines N`: more than N changed lines is a blocker; without it, more than 600 is a warning.
- `--committed` looks at commits only, ignoring the work tree.

**Exit code:** 0 clean, 1 warnings, 2 blockers.

**What it reports**
1. Scope: files changed outside `--files` (blocker).
2. Size: more than the line limit (split the PR).
3. Line endings: a carriage return in a `.sh` file is a blocker (the script then fails on the runner); mixed endings
   in another file are a warning. Source files are CRLF, shell scripts LF.
4. Debug leftovers in added lines.
5. Notes that need a sentence in the PR body: a touch of `src/engine/netproto.h` or the save code (protocol or save
   change), `CMakeLists.txt`, `.github/`, `resources/data/`, `CLAUDE.md`, `.claude/`, a new header.
6. The static checks (`tools/ci/static_checks.sh`; over 300 s is a blocker); their slow self-tests run only when the diff touches
   `tools/ci`.

**Then:** fix blockers; answer each warning in the PR body or fix it; label `ready` (and `runner-evidence` when the
proof is a runner run). No "PR ready" message to the coordinator.

Known false positive: mixed line endings reported for binary `.glb` files (#2545).

Do not: label `ready` with exit code 2; silence a warning by widening `--files` after the fact; skip it for a
"docs only" PR that also touches `tools/` (hosted CI treats `tools/` as code).

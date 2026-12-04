---
id: core.gotcha-stale-exe
title: A failed build plus a stale exe runs the old game: gate runs on the build's exit code
kind: gotcha
area: core
topics: [build, tests, shell]
sources: ["docs/notes/testing.md", "CLAUDE.md Testing", "docs/notes/incidents.md 2026-11-21", tools/quiet.sh, "#1876", "#1488"]
paths: [tools/quiet.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: a test "passes" or "fails" on code that is not yours; or a plain game window opens instead of the bench.

Cause: the build failed, the exe from the last good build is still there, and the run started anyway. An unknown flag
is ignored, so an old exe given a new `--test-*` flag just starts the game (testing.md).

What to do:
- Chain build and run with `&&`: `tools/quiet.sh -- cmake --build build/check -j 4 && tools/quiet.sh --
  build/check/bin/game.exe ...`. `quiet.sh` exits with the command's code.
- Never put a pipe before the `&&` of a gate: `cmd | tail && run` tests `tail`'s exit code, not the build's
  (incidents.md 2026-11-21: a slot request failed unseen this way).
- After a sandbox job, read which commit it built: it builds `HEAD`, not uncommitted changes.

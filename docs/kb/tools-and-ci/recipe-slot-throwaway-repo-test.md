---
id: tools-and-ci.recipe-slot-throwaway-repo-test
title: Test slot.sh in a throwaway git repo to avoid the shared machine state
kind: recipe
area: tools-and-ci
topics: [slot, tooling, testing]
sources: ["tools/slot.sh", "tools/slot.tests.sh", "#4012"]
paths: ["tools/slot.tests.sh", "tools/ci/static_checks.sh"]
confidence: code-verified
verified: 2026-12-14 04fe22b4 slot-tests-docs-redo-1200
status: draft
---
slot.sh derives its state root from the git common dir, shared by every worktree of the main checkout: running it inside a worktree reads and writes the machine's real queue and lock.

Recipe (tools/slot.tests.sh, #4012): mktemp -d, git init inside it, cd there, seed .machine-queue lines directly, then run slot.sh with SLOT_NAME set (one name per simulated session) and SLOT_DISK_WARN_GB=0, checking exit codes and the queue file. Never point a slot.sh test at the real checkout.

CI: tools/slot.tests.sh runs as check 17 of static_checks.sh (#4012), following check 16's pattern: a non-zero exit adds an error and fails the run. Check 17 is not behind STATIC_SKIP_SELFTESTS; the test takes ~12 s (a `sleep 3` and polling loops). It builds its repo with `mktemp -d` and `git init -q` and never commits, so it never touches the machine's real queue.

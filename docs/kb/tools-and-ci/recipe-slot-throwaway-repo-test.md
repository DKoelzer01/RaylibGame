---
id: tools-and-ci.recipe-slot-throwaway-repo-test
title: Test slot.sh in a throwaway git repo to avoid the shared machine state
kind: recipe
area: tools-and-ci
topics: [slot, tooling, testing]
sources: ["tools/slot.sh", "tools/slot.tests.sh", "#4012"]
paths: ["tools/slot.tests.sh"]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
slot.sh derives its state root from the git common dir, shared by every worktree of the main checkout: running it inside a worktree reads and writes the machine's real queue and lock.

Recipe (tools/slot.tests.sh, #4012): mktemp -d, git init inside it, cd there, seed .machine-queue lines directly, then run slot.sh with SLOT_NAME set (one name per simulated session) and SLOT_DISK_WARN_GB=0, checking exit codes and the queue file. Never point a slot.sh test at the real checkout.

---
id: progression.gotcha-gate-off-in-tests
title: A test that turns the research gate off hides ladder bugs
kind: gotcha
area: progression
topics: [tests, ladder, research]
sources: [src/space/progression_test.cpp, src/space/researchgate.h:ResearchGate_SetOn, "#1826", "#2869"]
paths: [src/space/progression_test.cpp, src/space/researchgate.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-B
status: reviewed
---
**Symptom.** `--test-progression full` failed at the tier 3 milestone hand-in: #1826 (--test-progression full fails at
the tier 3 milestone hand-in).

**Cause (from the issue).** `BuildFull()` called `ResearchGate_SetOn(false)` while the step list was being **built**,
not when the step ran, so the gate was off from the first frame and tier 3 passed without its milestone. On staging
the call sits inside a step ("research gate off for the rest of the ladder", after tier 4; seen in
`src/space/progression_test.cpp`).

**Second case.** #2869 (--test-progression fails at the kiln step): from the issue, the test's `Craft()` helper stashed
building stones, so `any_stone` recipes had nothing. Fixed: `Stash()` keeps up to `kKeepStone` of each of
the five building stones. A test helper, not the game.

**What to do.** In step-list tests, change global switches inside a step. When `--test-progression` goes red, suspect
the walkthrough's helpers first.

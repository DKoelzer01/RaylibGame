---
id: progression.gotcha-waitticks-lost-wakeup
title: Factory::WaitTicks could stall 30 s (lost wakeup)
kind: gotcha
area: progression
topics: [factory, threads, tests]
sources: [src/engine/factory.cpp:WaitTicks, src/engine/factory.cpp:SimLoop, "#1524"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
**Symptom.** A test or scenario using `Factory::WaitTicks(n)` now and then took 30 s (its timeout) though the sim had
run the ticks. #1524 (Factory::WaitTicks can stall 30 s: lost wakeup on tickCv).

**Cause.** The tick counter was raised without the mutex the waiter's condition variable uses, so the notify could
arrive between the waiter's check and its wait.

**Fix (in staging; the issue is still open).** `SimLoop` raises `tickCount` under `tickCvMutex` before notifying.

**What to do.** Any new value a waiting thread tests (ticks done, results ready) is changed under the same mutex the
wait uses. Keep the 30 s limits: they turn a hang into a slow, visible failure. A wait that takes exactly its timeout is
a lost wakeup, not a slow machine.

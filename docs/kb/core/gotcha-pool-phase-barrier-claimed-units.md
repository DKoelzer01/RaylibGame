---
id: core.gotcha-pool-phase-barrier-claimed-units
title: An in-pool phase barrier must gate on claimed units, not on pinned peer parts
kind: gotcha
area: core
topics: [jobs, threads, parallel, deadlock]
sources: [src/engine/jobsystem.h:ParallelParts, src/engine/jobsystem.cpp:clearQueued, "#1671", "#747"]
paths: [src/engine/jobsystem.h, src/engine/jobsystem.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 6a4c54df kb-fold-water-flowmeter-971-976
status: draft
---
A `ParallelParts` body that spin-waits for a specific peer part (a pinned-slice phase barrier: part w waits for part w') can deadlock under a capped pool: w' sits in a queued helper job while w spin-waits holding the worker. `ParallelParts`' own #1671 safety (jobsystem.h: the caller and the helper jobs pull part indices from one atomic counter, so the caller runs every part no worker claims) covers the fan-out barrier itself, but a barrier inside a part body has no such fallback: a queued helper cannot start while every worker spin-waits.

Safe pattern for a barrier inside a pool job: dynamic claim units per phase - an atomic next counter per phase; a worker claims units with fetch_add and runs them; it waits only on a per-phase completion counter that only resident claimers raise, so every waited-on unit has a running executor. Corollary: unit bodies inside such a barrier must never block on anything outside the pool (submit-and-wait, I/O). See `core.job-system` (fan-out cost of the CPU fluid tick, #747).

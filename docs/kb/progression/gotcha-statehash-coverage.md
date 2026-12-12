---
id: progression.gotcha-statehash-coverage
title: Factory::StateHash does not cover all sim state
kind: gotcha
area: progression
topics: [determinism, factory, tests, multiblocks]
sources: [src/engine/factory.cpp:StateHash, src/engine/factory.cpp:Machine, "#1015"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c Progression
status: reviewed
---
**Symptom.** A determinism test or the `determinism/state-hash` scenario passes although two runs differ, or a new
piece of machine state is never caught by `Factory.PlotsTickedOnFourWorkersMatchOneWorker`.

**Cause.** The per-plot `StateHash` (`src/engine/factory.cpp`) mixes only: each machine's part, type, recipe, progress,
energy, fuelEU, status, water, heat, fuel slot, input and output items and counts, `rotAcc`, a chosen `alt`; item nets'
credit and round-robin; the rotation hash; belt checksums; drills' deposit, budget, grade carry and too-close flag; and
the shared deposit pools. It skips multiblock jobs (`Machine::jobs`), hatch reservations, `chanceCarry`, `euCarry`,
`strike`, `mode`, `pick`, `variant`, `tier`, `fire`, disassembly state (`disSlot`, `disCarry`, `disRng`), stack
fractions (`centi`), item records (`data`) and summary caps. No ruling or comment says the gaps are intended: treat them as omissions (area session, 2026-12-04).

**What to do.** A spec that adds sim state says whether it goes into `StateHash` (golden hashes then change). Do not
cite a matching hash as proof for state it skips; assert that state directly in the test.

**Two hashes (2026-12-12).** The anon per-plot `StateHash(ps)` covers machines, item nets (credit, round-robin), `rotAcc`, `alt`, the rotation hash, belts (`Belt_Checksum`) and drills (deposit, depBudget, gradeCarry, tooClose); it has no positions and no deposit pools. The aggregate `Factory::StateHash` sorts the per-plot hashes by (body, plot) and also mixes `Factory::depositLeft`. So two plots with the same layout hash identically per plot (only the keys differ), and a per-region table built from `StateHash(ps)` excludes drill residue (`depositLeft`), which varies with tick order.

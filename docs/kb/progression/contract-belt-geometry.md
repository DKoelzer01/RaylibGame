---
id: progression.contract-belt-geometry
title: Belt geometry is constrained in one place, Conduit_ValidRun, and both write paths gate on it
kind: contract
area: progression
topics: [belts, conduits, plots]
sources: [src/engine/conduit.cpp:Conduit_ValidRun, src/engine/plots.cpp:Plot::addRun, src/engine/conduit.cpp:Conduit_CheckPlace, "#1695"]
paths: [src/engine/conduit.cpp, src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 p2-3893-batch2
status: draft
---
**Contract.** Belt geometry is constrained in one place: `Conduit_ValidRun` (src/engine/conduit.cpp:156-178). A `ConduitKind::Belt` run must have `size == kBeltWidth`, be horizontal (every point on the same y), have y a multiple of 8 (cell-floor aligned) and even x and z. `Conduit_CheckPlace` (conduit.cpp:298) re-checks a run at placement, and TEST(Conduit, BeltValidAndSlots) (conduit.cpp:899) pins the rules.

**Both write paths gate on it.** `Plot::addRun` (src/engine/plots.cpp:1867) accepts Belt and Tube, forces `kBeltWidth` for Belt, and returns 0 when `Conduit_ValidRun` fails (:1870). The plots7 save "run/belts" load path (plots.cpp:2014-2024) re-runs the check per run (:2023) and silently drops a run that fails: a hand-edited or corrupt save cannot inject an invalid belt, it just loses the run. `AddBeltBlock` (conduit.cpp:68) is the in-game builder path.

**Tubes are not belts** (#1695): tubes are the higher-tier belt replacement (`ConduitKind::Tube`, `kTubeWidth`), and the T5 storage network gets its own fiber cable -- it is never built on tubes. Nothing in this contract applies to tube runs beyond the shared `ConduitKind` plumbing.

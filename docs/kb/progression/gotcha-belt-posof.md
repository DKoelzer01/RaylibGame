---
id: progression.gotcha-belt-posof
title: "Belt_PosOf never looks at the run kind: it works for tubes, and belt-only assumptions pass silently"
kind: gotcha
area: progression
topics: [belts, conduit, tube, tests]
sources: [src/engine/beltsim.cpp:Belt_PosOf, "#3811", "#547"]
paths: [src/engine/beltsim.cpp, src/engine/conduit.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
status: draft
---
**Trap:** `Belt_PosOf` (`src/engine/beltsim.cpp`) returns a slot's position along the conduit centreline in 1/64-cell units, or -1 when it is off the run. It never inspects `ConduitRun::kind`, so it works unchanged for a `Tube` run (#3811): tube adjacency is testable through centreline membership like a belt's. The reverse is the trap: a belt-only assumption (direction, speed, item visuals, throughput rules) silently accepts tube geometry through this function and misbehaves instead of failing. Check `kind` where the behaviour differs.

---
id: progression.gotcha-factory-phase-lock
title: A uniformly fed factory reads zero working machines on single ticks
kind: gotcha
area: progression
topics: [tests, factory, scenarios]
sources: [tests/scenarios/perf_factory_base.cpp, tests/scenarios/perf_factory_scale.cpp, "#4980"]
paths: [tests/scenarios/perf_factory_base.cpp, tests/scenarios/perf_factory_scale.cpp, src/engine/factory.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Symptom:** a scenario fails now and then with "fed chains work = 0" or a macerator "working = 0" although the factory runs.

**Cause:** chains fed identically phase-lock, so `Factory::Stats().activeMachines` (and `Factory::Working` for one machine) can read 0 on a single tick (one tick in every 101, per the scenario comment).

**Do:** sample every frame over a window (about 5 s) and check the maximum or an ever-worked flag, never one tick. A machine-count check alone passes on a factory that produces nothing: add an `itemsMade` delta bound.

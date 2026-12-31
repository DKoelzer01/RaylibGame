---
id: progression.deadend-factory-stats-timing
title: factory/stats EU 3980 vs 4000 was not the summary sim
kind: deadend
area: progression
topics: [tests, factory, timing]
sources: ["#1406", tests/scenarios/factory_stats.cpp, "docs/notes/incidents.md"]
paths: [tests/scenarios/factory_stats.cpp, src/engine/factory.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 591525d98 coordinator-15
status: reviewed
---
**Seen** (2026-11-21, runner): `factory/stats` failed "EU used = 10 x 100 x 4" with 3980 against 4000, right after the
summary-sim merges. #1406 (factory/stats: EU used 3980 vs 4000 on the runner).

**Ruled out.** The summary sim: on the PC the scenario gives exactly 4000 with the summary on and with
`RAYLIBGAME_FACTORY_SUMMARY=0`. `Factory::SetCameraNear` is called by the host server, which this scenario does not run.

**What it is.** A test fault: the minute window sums finished one-second buckets only, and the scenario read it 2
ticks after the last craft, so that second's work was missing on a slower runner (20 EU is 5 ticks at 4 EU per tick).
The scenario now waits `Factory::WaitTicks(kTicksPerSecond + 2)` before reading (comment in
`tests/scenarios/factory_stats.cpp`). The issue was closed on 2026-12-10.

**Do not** re-open the summary code for a small shortfall in a windowed statistic. Let a full factory second pass
before reading a window (`progression.tick-clock`).

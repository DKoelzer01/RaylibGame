---
id: progression.tick-clock
title: How the factory gets its ticks (Advance, WaitTicks, lockstep)
kind: subsystem
area: progression
topics: [factory, time, tests, determinism]
sources: [src/engine/factory.cpp:Advance, src/engine/factory.cpp:GrantTicks, src/engine/factory.cpp:WaitTicks, src/engine/factory.h:SkipTicks, "#1524", "#1015", "#2691"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab67 kbp3-g2
status: reviewed
---
`Factory::Advance(float simDt)` (main thread, each sim step) adds `simDt * 20 * speed` to an accumulator and grants whole
ticks to the sim thread through `GrantTicks(n, cap)`. `Factory::SetSpeed` sets `speed` (scenarios use up to 200x).

- **Normal mode:** the grant is capped at `max(2, 20 * speed / 4)` outstanding ticks, so the sim is at most about 250 ms
  of play behind (5 ticks at 1x, 5 x speed in general) and a slow machine drops ticks instead of queueing them. The sim therefore runs on wall time: the
  number of ticks done at a given frame is not exact.
- **Lockstep** (`RAYLIBGAME_FACTORY_LOCKSTEP`, see `progression.switch-factory-lockstep`): the grant is uncapped and `Advance` waits (up to 30 s)
  until every granted tick ran, so ticks match frames exactly.
- `Factory::WaitTicks(n)` grants n ticks and blocks until they ran (30 s limit). Tests use it.
- `Factory::SkipTicks(n)` moves the tick clock on by n without running any tick: summary plots make up the time by rates at their next advance, measuring and near windows shift (`src/space/main.cpp` calls it when an empty dedicated server resumes, #2691 (idle
  server burning a core)).
- A joined client (`Factory::SetRemote`) runs no ticks; it shows the host's views.

**Why.** The game must not stall when the factory is slow, but tests and replays need exact tick counts.

**Settling an insert.** A single `WaitTicks` then one assert can fail on a slow runner (#3912: a chest read empty): the
30 s limit is silent, and an insert for a part the sim does not know yet is refunded, not queued. Poll the effect
(`Factory::Sync`, `Factory::WaitTicks(2)`, under a wall-clock deadline) and do not insert again on a timeout, or a late
first insert counts twice.

**Do not** judge a scenario at an exact sim time against factory output without lockstep or `WaitTicks`; wait for the
effect instead (`c.waitingForWall("what")`, docs/notes/testing.md). See `progression.deadend-factory-stats-timing`.

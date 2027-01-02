---
id: progression.switch-factory-lockstep
title: RAYLIBGAME_FACTORY_LOCKSTEP (exact ticks per frame)
kind: switch
area: progression
topics: [factory, determinism, env, tests]
sources: [src/engine/factory.cpp:Lockstep, src/engine/factory.cpp:Advance, "#1015"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab6 kb-progression3-g1
status: reviewed
---
`RAYLIBGAME_FACTORY_LOCKSTEP`, read with `EnvFlag()` in `Lockstep()` (`src/engine/factory.cpp`): unset, "", "0",
"false", "off" are off.
- **Default: off.** `Factory::Advance` grants ticks and returns; outstanding ticks are capped at
  `max(2, 20 x sim speed / 4)` (a quarter second at the current speed), so the sim drops ticks under load.
- **On:** the grant is uncapped and `Advance` blocks until every granted tick ran (30 s limit). Ticks then match
  frames exactly, so a run with a fixed dt is repeatable.

A scenario sets it per run with `s.env` (`src/space/scenario.h`). Those that do include `determinism/state-hash`,
`factory/rotation` (#4797: so a loaded runner drops no tick) and some playtest scenarios (`tests/scenarios/playtest_*.cpp`).
Without it, wait for the effect (`progression.tick-clock`).

Use it for replay and hash comparisons (#1015 (determinism hashes and replay tests)). Do not turn it on in play: a slow
factory would stall the frame.

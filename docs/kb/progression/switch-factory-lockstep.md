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
verified: 2026-12-04 b5be3c6c Progression
status: reviewed
---
`RAYLIBGAME_FACTORY_LOCKSTEP`, read with `EnvFlag()` in `Lockstep()` (`src/engine/factory.cpp`): unset, "", "0",
"false", "off" are off.
- **Default: off.** `Factory::Advance` grants ticks and returns; the sim may be up to about 250 ms of game time behind
  and drops ticks under load.
- **On:** the grant is uncapped and `Advance` blocks until every granted tick ran (30 s limit). Ticks then match
  frames exactly, so a run with a fixed dt is repeatable.

A scenario sets it per run with `s.env` (`src/space/scenario.h`). On staging only `determinism/state-hash`
(`tests/scenarios/determinism_state_hash.cpp`) does; no workflow or other test sets it. The flaky wall-time factory
scenarios do not use it, and it is not their fix (area session, 2026-12-04): they test the game as played, on wall time,
so they wait for the effect (`progression.tick-clock`).

Use it for replay and hash comparisons (#1015 (determinism hashes and replay tests)). Do not turn it on in play: a slow
factory would stall the frame.

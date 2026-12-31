---
id: progression.switch-factory-sleep
title: RAYLIBGAME_FACTORY_SLEEP (sleeping machines and nets)
kind: switch
area: progression
topics: [factory, performance, env]
sources: [src/engine/factory.cpp:sleepOn, "#1214", "docs/notes/architecture.md"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab6 kb-progression3-g1
status: reviewed
---
`RAYLIBGAME_FACTORY_SLEEP` (read with `getenv` in `src/engine/factory.cpp`, variable `sleepOn`).
- **Default: on.** Idle machines and conveyor item nets sleep and are skipped until something wakes them. (Thin belts
  have their own sleep, `Belt_Wake`; this switch does not turn it off.)
- **Off** only when the value starts with `0` (`RAYLIBGAME_FACTORY_SLEEP=0`). "false" or "off" do **not** turn it off:
  this is not `EnvFlag()`.

Use it for an A/B when a machine "never wakes": if the bug goes away with `=0`, a wake is missing (an insert, a net
change, a layout change). Sleeping must not change results:
`Factory.SleepingMachinesAndNetworksChangeNothingButTheTime`. From #1214 (sleeping machines and conveyor networks).

---
id: progression.switch-factory-summary
title: RAYLIBGAME_FACTORY_SUMMARY and _SUMMARY_LOG
kind: switch
area: progression
topics: [factory, summary, env]
sources: [src/engine/factory.cpp:summaryOn, src/engine/factory.cpp:summaryLog, "#1261", "#1406"]
paths: [src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab6 kb-progression3-g1
status: reviewed
---
`RAYLIBGAME_FACTORY_SUMMARY` (`getenv`, variable `summaryOn`).
- **Default: on.** Far plots measure for 60 s and then run in summary (`progression.plot-modes-summary`).
- **Off** only when the value starts with `0`. Far plots then keep stepping once a second with a 20-tick step.
  Not `EnvFlag()`: "off" and "false" leave it on.
- Cost of off: in #1406 (factory/stats EU 3980 vs 4000) the same 4.6 s of sim took 31 s of wall time with `=0` against
  1.3 s with the summary on (one measurement in the issue, 2026-11-21; unverified).

`RAYLIBGAME_FACTORY_SUMMARY_LOG` (`getenv`, `summaryLog`): on only when the value starts with `1`; logs each plot's
mode changes with its caps and each summary advance.

Use `=0` to check whether a far-plot bug is in the summary or in the machines.

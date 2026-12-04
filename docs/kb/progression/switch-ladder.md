---
id: progression.switch-ladder
title: RAYLIBGAME_LADDER=0 (research gate off)
kind: switch
area: progression
topics: [ladder, research, env]
sources: [src/space/researchgate.cpp, src/space/researchgate.h, "#1271"]
paths: [src/space/researchgate.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d progression-verify
status: draft
---
`RAYLIBGAME_LADDER` (raw `getenv`, read once on the first `ResearchGate_On()` call in `src/space/researchgate.cpp`).
- **Default: gate on** (since ladder step L6b of #1271 (ladder change: tier rewrite, research gating from tier 3)).
- **Off** only when the value's first character is `0`. `false`, `off` and an empty value leave it **on** (not
  `EnvFlag()`). Off: no hand recipe, placement or machine recipe is locked by research; tome pages still gate when
  magic is on.
- Code can also switch it: `ResearchGate_SetOn(bool)` (tests do).

Creative mode and scripted placements are free either way. A scenario that places a gated machine through the player's
real input path needs the node done or the gate off. Related: `RAYLIBGAME_LADDER_STACK_FACING` in `buildtool.cpp` is a
different thing (an A/B for stacking climbing ladders, also raw `getenv`, off on a leading `0`).

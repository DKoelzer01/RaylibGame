---
id: art.gotcha-shot-tolerance
title: Every art scenario shot uses tolerance 100: the baseline comparison never fails
kind: gotcha
area: art
topics: [tests, scenarios, baselines, shots]
sources: [src/space/scenario.cpp:CompareShot, tests/scenarios/visual_art_anvil.cpp, tests/scenarios/visual_art_part_tiles.cpp]
paths: [src/space/scenario.cpp, tests/scenarios/visual_art_anvil.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Symptom: a model or tile change makes a part look wrong, and every `visual/art-*` scenario still passes.

Cause: `CompareShot` passes when the percentage of differing pixels is at or under `tolPct`, and every `c.shot` call
in the 37 `tests/scenarios/visual_art_*.cpp` files passes `100.0`. The shots are recordings for someone to look at;
the baseline on the share is only what a later diff is made against.

What does fail a run: the scenario's own `c.check` lines (draw counters, `plot->meshTriangles()`, material
lookups), a wait that passes its deadline (a model that never loads), a baseline file that cannot be written.

What to do: in a spec, never write "the baseline shot guards this". Name a counter or state check that fails on
base, and say who looks at the shot. A real pixel guard needs a tolerance under 100 (`art.switch-baseline-update`);
no art scenario has one.

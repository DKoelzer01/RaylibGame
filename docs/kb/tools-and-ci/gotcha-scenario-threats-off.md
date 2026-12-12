---
id: tools-and-ci.gotcha-scenario-threats-off
title: Scenario runs pass --bench 0.1, so threats are off and creatures stay peaceful unless the scenario re-enables them
kind: gotcha
area: tools-and-ci
topics: [scenarios, creatures, combat]
sources: [src/space/scenario.cpp, src/space/main.cpp, src/space/animals.cpp, "#3433"]
paths: [src/space/scenario.cpp, src/space/main.cpp, src/space/animals.cpp, tests/scenarios/]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
The scenario launcher (`src/space/scenario.cpp`) builds argv starting `--bench 0.1`, so every scenario is a bench run, and
`src/space/main.cpp` does `if (bench && !benchThreats && !benchAnimalPath) Animals_SetThreats(false)`. With threats off the
animal brain is peaceful (`animals.cpp`: `bi.peaceful = !threatsOn || Difficulty_ThreatScale() <= 0.0f`) and the legacy
hostile path is gated too: no scenario creature hunts or attacks a player. **Symptom:** a scenario that pins a hostile
creature next to a player waits for a hit and times out with the creature never aggroing.

**Fix, in the scenario:** call `Animals_SetThreats(true)` from a step (it is read per brain decision, so any point before the
attack works). Do not add `--test-threats` to the scenario args: it also drives main.cpp's own bench threat flow (it spawns
dusk stalkers after dark) and contaminates the scenario. `Difficulty_ThreatScale()` is 0 on Peaceful difficulty (default
difficulty is 1), so on a peaceful world threats alone are not enough.

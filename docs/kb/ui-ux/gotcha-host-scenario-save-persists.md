---
id: ui-ux.gotcha-host-scenario-save-persists
title: A --host scenario's save is deleted at setup since #4546; older advice about stale saves is out of date
kind: gotcha
area: ui-ux
topics: [scenarios, multiplayer]
sources: [src/space/scenario.cpp:ClearHostSave, src/space/scenario.cpp:Scenario_Setup, "#3535", "#4546"]
paths: [src/space/scenario.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
A scenario's `--host saves/...` argument makes main.cpp load that save from the CWD if it exists, instead of the run's scratch save. Before #4546 the file survived between runs, and stale animals, plots and player records decided verdicts (net/remote-shot #3535, net/skill-slot).

Now `Scenario_Setup` calls `ClearHostSave` (scenario.cpp): it deletes the save named after `--host` and its `.erosion`, `.regions/`, `.backups/`, `.players/` and `.s0`, then copies the shared erosion bake back. Each run starts from a new world. Unit test: `Scenario.ClearHostSaveRemovesStalePaths`.

So a failure of a `--host` scenario is not explained by an earlier run's save. It is still true of a save the game is given outside a scenario run (tool scripts, a manual `--host`).

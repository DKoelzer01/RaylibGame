---
id: tools-and-ci.recipe-scenario-frozen-picture
title: "Recipe: before/after pictures of a still scene - use render/static-look and its freeze levers"
kind: recipe
area: tools-and-ci
topics: [scenarios, captures, determinism, rendering]
sources: ["tests/scenarios/render_static_look.cpp", "src/space/scenario.cpp:Scenario_PrepareArgs", "src/space/animals.cpp:AnimalsFrozen", "#4268", "#5165", "kb proposal 2050"]
paths: [tests/scenarios/render_static_look.cpp, src/space/scenario.cpp, src/space/animals.cpp, src/engine/world.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1fd2e919 kb-tools-5
status: draft
---
For a counted before/after picture gate, do not write a new scene: run `$GAME --scenario render/static-look` (or `render/static-look-water`), optionally `--render-scale 50 --aa taa --sun-elev 8`. It writes shots/static-look[-water].png in the run folder and notes an FNV-1a hash of the pixels.

What it holds still, for reuse in another scenario:

- Game clock: each step sets `gGameClock` to a constant. Scenario_Frame runs before main.cpp adds frameDt, so the drawn value is constant only under the fixed 1/60 step.
- Env (s.env): RAYLIBGAME_WEATHER_FORCE=0, RAYLIBGAME_WIND=0, RAYLIBGAME_ANIMALS=0 (Animals_Update returns at once). WIND=0 also turns off aeolian erosion: the terrain and the bake key change, hence the tag "bakes" (a cold bake is expected).
- Sun: `--sun-elev`. Camera: fixed spot, player velocity cancelled. Hold: 90 frames counted in frames, not seconds.
- From Scenario_PrepareArgs for every scenario: fixed seed, `--preload 0`, fixed 1/60 step, fluid lockstep, no bench warmup. Command-line arguments come after the scenario's own and win.
- The picture is read inside the frame (gScenarioGrabScene): a step runs before BeginDrawing.

Not held by the scenario: world.cpp's translucent submit takes the mana-field drift from wall-clock `GetTime()`, so such a part on screen can differ between runs. The file header's `fmod(GetTime(), 3600)` wording no longer matches that code.

Unverified: that two runs of one build differ by 0 pixels on a given GPU. Run it twice before using the count as a gate.

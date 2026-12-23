---
id: art.switch-baseline-update
title: "RAYLIBGAME_BASELINE_UPDATE and RAYLIBGAME_BASELINES: the shot baselines art scenarios compare with"
kind: switch
area: art
topics: [env, scenarios, baselines, shots]
sources: [src/space/scenario.cpp:CompareShot, src/space/scenario.cpp:Scenario_BaselineDir, "#2461", tests/scenarios/magic_burden_shade.cpp]
paths: [src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
A scenario's `c.shot(name, tolPct)` compares the shot with `<baseline dir>/<scenario name with / as _>/<name>`
(e.g. `visual_art-anvil/art_anvil_front`), both shrunk to 320 x 180: the check is the percentage of pixels differing
by more than 24 in a channel, at or under `tolPct`. Every art scenario passes 100.0, so there the comparison cannot
fail (`art.gotcha-shot-tolerance`). A failed comparison writes `<name>_diff.png`.

- `RAYLIBGAME_BASELINE_UPDATE` (read with `getenv` + `atoi`, so `1` is on; unset or `0` off): the shot **replaces**
  the baseline and the check passes.
- No baseline yet: the shot is recorded as the baseline and the check passes (it fails only if the file cannot be
  written, e.g. the share is offline).
- `RAYLIBGAME_BASELINES` (a path): the baseline directory. Default `//DEWEYSERVER/files/claude-media/raylib-baselines`
  (= `Z:\claude-media\raylib-baselines`). Baselines are not in git.
  When unset and the share is unreachable (Linux), `<results folder>/baselines` (`--scenario-out`), logged; a new
  results folder has no baselines, so its shots are recorded, not compared (#4997).
- A shot that was recorded or replaced is marked "recorded, not compared": in the console, in `results.json`
  (`recorded_not_compared` on the check, `shots_not_compared` per run) and in the report. The verdict stays PASS.

Who confirms: nobody (a test switch). Look at the shot before an update and say so in the PR.

**Trap:** the `<results folder>/baselines` fallback does not exist until a first shot is written, and `tests/scenarios/magic_burden_shade.cpp` takes its shot only when `Scenario_BaselineDir()` is already a directory: with no store it notes "no baseline store" and shoots nothing.

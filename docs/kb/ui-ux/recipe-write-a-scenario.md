---
id: ui-ux.recipe-write-a-scenario
title: How to write a new scenario (name, owner line, runner tag, steps, checks)
kind: recipe
area: ui-ux
topics: [scenarios, testing, recipe]
sources: [src/space/scenario.h, tools/ci/static_checks.sh, .github/workflows/selfhosted.yml, tests/scenarios/input_rmb_consume.cpp, tools/ci/scenario_owners.txt, tools/ci/scenario_map.txt, "docs/notes/testing.md", "CLAUDE.md Testing"]
paths: [src/space/scenario.h, tests/scenarios, tools/ci/scenario_owners.txt, tools/ci/scenario_map.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
1. **Name and file.** `SCENARIO("area/name")` in `tests/scenarios/<area>_<name>.cpp` (a new .cpp needs `cmake build/check` rerun). The name must match a regex in `tools/ci/scenario_owners.txt` (first match wins; static check 9 fails a new scenario without one, #2206): `ui, input, saves, net, audio, player, survival, quests, adventure, hazards` -> UI/UX; `factory, build, machines, research, magic, skills, craft, farm` -> Progression (so `magic/spell-*` failures route to Progression although UI/UX writes them); `harness/`, `perf/`, `determinism/` -> Tools. Include `"scenario.h"`; keep state in a static struct in an anonymous namespace.
2. **Definition.** `s.tags` must put the scenario in exactly one runner list (static check 5; `.github/workflows/selfhosted.yml`, else it never runs, #1367): part 1 `fluid, frames, factory`; part 2 `craft, skills, world, caves, combat, creatures, audio, net`; or `pose`, `worldgen`. That is why spell scenarios carry `magic, factory` and net ones `multiplayer, net`. Copy a neighbour. `s.world` stays `Sandbox` unless the test needs a planet. Put env switches in `s.env` (for magic: `RAYLIBGAME_MAGIC=1`, `RAYLIBGAME_MAGIC_ALL=1`) and extra flags in `s.args`.
3. **Settle step.** First step returns false while `c.T < 1.0 || !WorldIdle()`; place the player with `LocalSession().player.placeAt(c.world, *c.body, c.body->toWorld(pos))` and set `player.forward = c.body->dirToWorld(dir)`.
4. **Act.** Drive gameplay with synthetic input (`ui-ux.scenario-synthetic-input`) or direct calls to the model and test hooks (`GameUI_Test*`, `Host_Test*`, `gMenuRequest`). Never real keys or mouse. Net scenarios: `ui-ux.gotcha-inprocess-clients`.
5. **Check.** `c.check("what must be true", cond, detail)`, `c.eq`, `c.between`. Name checks as statements: the failed names are the verdict. A step returns true when done; give each step a deadline in sim seconds. For work that takes wall time call `c.waitingForWall("what")`.
6. **Camera.** `c.camera(eye, target, up)` so the recording shows what is tested; never inside terrain (#1428, `s.expectNoClip`).
7. **Clean up.** Clear `gScenarioInput` and `gFakeHeld` in the last step.
8. **Map.** If the scenario guards specific source files, add or extend a line in `tools/ci/scenario_map.txt` (`<regex of files> | <scenarios or tag:X>`).
9. **Run** it in the sandbox: `tools/quiet.sh -- tools/sandbox.sh '$GAME --scenario area/name --scenario-no-record'`; three times if it waits on anything. Locally it needs the machine slot. For a fix, show it fails on the base first (`must_fail_on_base=true` in a code_worker chunk).
10. Run `tools/ci/prereview.sh` before `ready`.

Do not add a `--test-*` flag for a new test, do not use `c.shot` unless `s.needsRender = true`, and do not time anything with the wall clock.

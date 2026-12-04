---
id: lighting.test-map-where-tests-run
title: Test map: where Lighting's tests run, scenario tags and no-render
kind: test-map
area: lighting
topics: [ci, runner, pc, scenarios, tags, env]
sources: ["docs/notes/testing.md", "CLAUDE.md Testing", tools/ci/static_checks.sh, src/space/scenario.cpp:NeedsPictures, src/space/scenario.h:ScenarioDef, src/engine/scene.cpp:Scene::drawScene, src/engine/headless.h:NoRender, tests/scenarios/visual_art_ranged.cpp, tests/scenarios/perf_factory_base.cpp, .github/workflows/selfhosted.yml]
paths: [tools/ci/static_checks.sh, src/space/scenario.cpp, src/space/scenario.h, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: [lighting.gotcha-scenario-tags-runner, lighting.switch-no-render]
verified: 2026-12-04 b5be3c6c lighting-verify
status: draft
---
| what | where | how |
|---|---|---|
| unit tests, static checks, builds | hosted CI, every PR ("CI ok") | automatic |
| scenarios with a runner tag (`fluid`, `frames`, `factory`, `craft`, `skills`, `world`, `caves`, `combat`, `creatures`, `audio`, `net`; `budget` scenes apart), GPU bit-exact terrain, server/join | deweyserver runner (has a GPU) | `gh workflow run selfhosted.yml -r <branch>`; read with `ci_summary`, `scenario_history` |
| compile and headless loops | build sandbox | `tools/sandbox.sh '<command>'`; no slot |
| scenarios with only local tags, captures, timing, camera feel | the user's PC | machine slot; windows open unfocused; `capture` skill |

**Tags decide where a scenario runs, not its name.** Static check 5 (an error) wants every scenario to match one runner step's tag list or to hold a local-only tag: `perf`, `visual`, `fx`, `light`, `local` (`LOCAL_ONLY_TAGS`, tools/ci/static_checks.sh). A local-only tag only excuses a scenario from the runner: one that also has a runner tag runs there (`light/torch-room` and `visual/mana-field` carry `world`). Keep a scenario off the runner by leaving runner tags out: `visual/art-ranged` is `visual`, `art`, not `combat` (art models need GL and the model files); `perf/factory-base` is `perf`, `budget`, not `factory`.

**No-render.** `RAYLIBGAME_SCENARIO_NO_RENDER=1` (`EnvFlag`, scenario.cpp; the PR tiers set it) applies to a run that keeps no recording and whose scenario needs no pictures. Then `NoRender()` is true and `Scene::drawScene` returns after the camera and light direction updates: no `onSubmitModels`, `onDraw3D`, `onDraw3DLate`, shadow maps or composite, so draw counters stay 0. Simulation and streaming still run. A scenario draws anyway when `s.needsRender = true`, it has the `visual` tag, it is a legacy bench, or its name starts with `visual/`, `light/` or `perf/` (`NeedsPictures`). `c.shot` fails in a no-render run. So `fx/` and `render/` scenarios that read the screen or a draw counter set `s.needsRender = true` (e.g. `fx/dust-near-eye`).

**Other guards:** static check 4 (the `renderOrigin` count per file, a warning: `lighting.render-origin`); `s.expectNoClip` fails a run whose camera or player was inside solid (`lighting.gotcha-bench-camera-in-terrain`).

**In a spec:** state the tags and why, where the evidence run happens, and keep logic a headless test needs out of draw functions. Known failures: tools/ci/known_failures.txt. General version: `water.test-map-where-tests-run`.

---
id: lighting.test-map-where-tests-run
title: Test map: where Lighting's tests run and how scenario tags decide it
kind: test-map
area: lighting
topics: [ci, runner, pc, scenarios, tags, env]
sources: ["docs/notes/testing.md", "CLAUDE.md Testing", tools/ci/static_checks.sh, src/space/scenario.h:ScenarioDef, tests/scenarios/visual_art_ranged.cpp, tests/scenarios/perf_factory_base.cpp, tests/scenarios/combat_spell_bolt.cpp, tests/scenarios/visual_machine_states.cpp, .github/workflows/selfhosted.yml]
paths: [tools/ci/static_checks.sh, src/space/scenario.cpp, src/space/scenario.h, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: [lighting.gotcha-scenario-tags-runner]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
| what | where | how |
|---|---|---|
| unit tests, static checks, builds | hosted CI, every PR ("CI ok") | automatic |
| scenarios with a runner tag (`fluid`, `frames`, `factory`, `craft`, `skills`, `world`, `caves`, `combat`, `creatures`, `audio`, `net`; `budget` scenes apart), GPU bit-exact terrain, server/join | deweyserver runner (has a GPU) | `gh workflow run selfhosted.yml -r <branch>`; read with `ci_summary`, `scenario_history` |
| compile and headless loops | build sandbox | `tools/sandbox.sh '<command>'`; no slot |
| scenarios with only local tags, captures, timing, camera feel | the user's PC | machine slot; windows open unfocused; `capture` skill |

**Tags decide where a scenario runs, not its name.** Static check 5 (an error) wants every scenario to match one runner step's tag list or to hold a local-only tag: `perf`, `visual`, `fx`, `light`, `local` (`LOCAL_ONLY_TAGS`, tools/ci/static_checks.sh). A local-only tag only excuses a scenario from the runner: one that also has a runner tag runs there (`light/torch-room` and `visual/mana-field` carry `world`). Keep a scenario off the runner by leaving runner tags out: `visual/art-ranged` is `visual`, `art`, not `combat` (art models need GL and the model files); `perf/factory-base` is `perf`, `budget`, not `factory`.

**Runner tags that also draw.** `combat/spell-bolt` (`combat`, `visual`) and `visual/machine-states` (`visual`, `factory`) run on the runner and are drawn there. Tags such as `magic`, `planet`, `lights`, `terrain`, `machines`, `shadows` are in no runner list: with only those and a local tag a scenario stays on the PC.

**No-render:** the runner's PR tiers skip all drawing unless the scenario needs pictures: `lighting.switch-no-render`.

**Other guards:** static check 4 (the `renderOrigin` count per file, a warning: `lighting.render-origin`); `s.expectNoClip` fails a run whose camera or player was inside solid (`lighting.gotcha-bench-camera-in-terrain`).

**In a spec:** state the tags and why, where the evidence run happens, and keep logic a headless test needs out of draw functions. Known failures: tools/ci/known_failures.txt. General version: `water.test-map-where-tests-run`.

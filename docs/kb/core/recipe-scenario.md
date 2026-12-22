---
id: core.recipe-scenario
title: "Recipe: write and run a scenario (the way to test gameplay in a running world)"
kind: recipe
area: core
areas: [core, ui-ux]
topics: [tests, scenarios, harness]
sources: [src/space/scenario.h, src/space/scenario.cpp:Scenario_PrepareArgs, tests/scenarios/determinism_state_hash.cpp, tests/scenarios/saves_migrate.cpp, tools/ci/static_checks.sh, tools/ci/scenario_owners.txt, "docs/notes/testing.md Scenarios (Tier 2, #870)", "#870", "#2119", "#2335", "#2130", tests/scenarios/build_plot_start_aim.cpp, "#1771"]
paths: [src/space/scenario.h, src/space/scenario.cpp, tools/ci/scenario_owners.txt, tools/ci/static_checks.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
New tests are scenarios, not `--test-*` flags (CLAUDE.md). One file per scenario in `tests/scenarios/` (about 370 `SCENARIO(`
in 279 files at b5be3c6c); the glob compiles it into game.exe, no CMake edit.

**Shape** (src/space/scenario.h)
`SCENARIO("area/name") { s.tags = { "factory" }; s.world = ScenarioWorld::Sandbox; s.timeout = 60.0;`
`s.step("what this step does", 10.0, [](ScenarioCtx& c) { ...; return done; }); }`

- `s` is a `ScenarioDef`: `tags`, `world` (`Sandbox` default, or `Planet`), `seed` (42), `timeout` (180 wall s),
  `args` (extra game flags, e.g. `"--day"`), `env` (pairs set before the game starts), `record`, `needsRender`,
  `expectNoClip`, `realTime`, `lod`.
- A step runs every frame until it returns true; passing its deadline (sim seconds) fails the scenario.
- `c` is a `ScenarioCtx`: `c.world`, `c.body` (`world.objects[0]`), `c.field`, `c.t` (sim s in this step), `c.T` (sim s
  in the scenario), `c.frame`.
- Checks record a value and a verdict in results.json: `c.check(name, ok)`, `c.eq`, `c.near`, `c.lt`, `c.gt`,
  `c.between`; `c.metric` only reports; `c.fail(reason)` ends it; `c.note(text)`.
- The scenario passes when every check passed and every step finished.
- Common first step: wait for `c.T > 1.0 && WorldIdle()` with `c.waitingFor("an idle world")`.

**What the harness sets for every scenario** (`Scenario_PrepareArgs`)
- argv becomes `--bench 0.1 --seed <seed> --preload 0 --cache-verts 1 --window 960 540`, plus `--sandbox` for a sandbox
  world, plus either the recording flags (fixed 1/60 s frames) or `--fixed-dt 0.0166666667`, then `s.args`.
- env: `RAYLIBGAME_FLUID_LOCKSTEP=1`, `RAYLIBGAME_BENCH_WARMUP=0`, then `s.env` (`core.switch-lockstep`).
- A scratch save dir; results in `<--scenario-out DIR>/<name>/results.json`; the profiler on.

**Rules**
- Wait on state, never on the wall clock (`core.gotcha-sim-vs-wall-time`; static check 11).
- Use `--sandbox` for simulation work; `Planet` only when the test needs real terrain (a planet's first run bakes
  erosion).
- Every scenario needs an owner line in `tools/ci/scenario_owners.txt` (static check 9: an error for a new scenario)
  and must land in a runner step or carry a local-only tag (check 5): `core.test-map-where-tests-run`.
- A scenario that reads the screen sets `s.needsRender = true`; `c.shot` fails under no-render.

**Run**
- `game.exe --scenario area/name` (one, in this process); `--scenario tag:fluid`, `all` or `a,b` (each in its own
  process); `--scenario-list [tag:TAG]`; `--scenario-out DIR`; `--scenario-keep`; `--scenario-no-record`.
- Exit code 0 only for a PASS.
- Where: `tools/sandbox.sh '$GAME --scenario area/name --scenario-no-record'`, or the runner; on this PC only with the
  machine slot, inside a 15-minute limit.

**Multi-frame steps.** A step with its own file-scope `phase` or wait counter resets it only on the step's first frame (`if (c.t < 0.05) { phase = 0; }`). A reset that runs every frame after a wait gate undoes the phase change and the step hangs to its deadline. Give a `WorldIdle()` wait a frame cap with a failed `c.check` (#1771).

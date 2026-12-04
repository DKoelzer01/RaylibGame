---
id: tools-and-ci.recipe-new-scenario-in-ci
title: Making a new scenario run in CI - tags, owner, map, slow list
kind: recipe
area: tools-and-ci
topics: [scenarios, ci, tags, owners]
sources: [tools/ci/static_checks.sh, tools/ci/scenario_owners.txt, tools/ci/scenario_map.txt, tools/ci/nightly_scenarios.txt, tools/ci/nogl_exclude.txt, .github/workflows/selfhosted.yml, src/space/scenario.cpp:Scenario_PrepareArgs, "#1871", "#2121", "#2127"]
paths: [tools/ci/scenario_owners.txt, tools/ci/scenario_map.txt, tools/ci/nightly_scenarios.txt, tools/ci/nogl_exclude.txt, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
A scenario is a `SCENARIO("area/name")` file under `tests/scenarios/` (the harness is ui-ux's:
`tools-and-ci.contract-scenario-harness`). The file compiles in by being there (re-run CMake after adding a `.cpp`).
CI needs four more things; the PR that adds the scenario makes them.

1. **Tags decide where it runs** (static check 5 fails otherwise). The file's `s.tags = {...}` has exactly one of:
   - a part 1 tag (`fluid`, `frames`, `factory`) or a part 2 tag (`craft`, `skills`, `world`, `caves`, `combat`,
     `creatures`, `audio`, `net`): runs in the batch and full tiers;
   - `pose`: full tier only; `worldgen`: the weekly nightly (`worldgen/metrics-1` runs in every full run);
   - a local-only tag (`perf`, `visual`, `fx`, `light`, `local`): never on the runner; run it on the PC.
   A new area tag means adding it to one `--scenario tag:...` list in `.github/workflows/selfhosted.yml`.
2. **Owner** (static check 9): the name must match a line of `tools/ci/scenario_owners.txt`
   (`<regex> | <owner>`, first match wins). A new prefix needs a new line.
3. **Map** (`tools/ci/scenario_map.txt`): add the scenario, or its tag, to the lines for the source files it guards,
   so a PR that touches those files runs it in the affected tier. Editing the scenario file itself always selects it.
4. **Time.** If it takes more than about 100 s on the runner, add `name   # <seconds>` to the slow section of
   `tools/ci/nightly_scenarios.txt`: it then runs only in the full tier (nightly).

Also decide the hosted shards: a `sandbox`-world scenario without a local-only tag runs in the null-GL shards on every
PR. If it cannot pass without a GPU, add it to `tools/ci/nogl_exclude.txt` with the reason.

Check before pushing:
- `$GAME --scenario-list <name>` (in the sandbox) prints the scenario with its world and tags;
- `bash tools/ci/static_checks.sh origin/staging` passes checks 5, 9 and 11 (no wall-clock read without a
  `wall-clock: <why>` comment);
- after pushing, the `plan` job's "CI tier: ..." summary line of the PR's runner run lists it (do not run
  `ci_plan.sh` on the PC: `tools-and-ci.gotcha-shallow-fetch-in-shared-repo`).

Do not: add a `--test-` flag instead of a scenario; give a scenario tags from two runner lists (it would run twice,
and check 5 fails); assert on wall time on the runner (timing gates are off there:
`tools-and-ci.switch-timing-gates`).

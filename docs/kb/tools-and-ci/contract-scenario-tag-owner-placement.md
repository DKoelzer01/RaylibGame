---
id: tools-and-ci.contract-scenario-tag-owner-placement
title: "New scenarios: tag lists place them, owners come from prefix rules"
kind: contract
area: tools-and-ci
topics: [scenarios, ci, static-checks, owners]
sources: [tools/ci/static_checks.sh, tools/ci/scenario_owners.txt, tools/ci/ci_plan.sh, CMakeLists.txt, "kb proposal 2011", "#1367", "#2127", "#2223"]
paths: [tools/ci/static_checks.sh, tools/ci/scenario_owners.txt, tools/ci/ci_plan.sh, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-20 a730d9d2 kb-tools-ci-cards-1221
status: draft
---
Adding tests/scenarios/<name>.cpp needs no CMake, workflow or owner-file edit when:
- Build and registration: CMake globs tests/scenarios/*.cpp into the game target (CONFIGURE_DEPENDS); the SCENARIO macro's static ScenarioRegistrar (src/space/scenario.cpp:ScenarioRegistrar) fills the process-local registry; runner discovery is the compiled registry.
- Placement (static check 5, tools/ci/static_checks.sh): the scenario's tags must match exactly one of the workflow's four `--scenario tag:...` lists in .github/workflows/selfhosted.yml (headless part 1, part 2, pose twins, worldgen), or carry a local-only tag (perf, visual, fx, light, local). Matching no list, or more than one, is an error. The check reads only each file's first SCENARIO and first s.tags.
- Owner (static check 9): every scenario name must match a line of tools/ci/scenario_owners.txt (`<regex> | <owner>`, first match wins). The prefix lines cover most new names - e.g. ^(factory|build|machines|research|magic|skills|craft|farm|recipes)/ is Progression, so magic/ritual needs no edit; only a new top-level prefix needs a line. A scenario added or renamed against BASE with no owner is an error (tools/ci/scenario_owners.sh), else a warning (#2223).
- PR selection: tools/ci/ci_plan.sh runs a changed scenario file's own scenarios by name unless local-only or on the nightly slow list; the adding PR needs no scenario_map.txt line.
Exceptions: a new tag in no list needs one workflow tag-list edit; an owner prefix line does not make check 5 pass (check 5 judges tags, check 9 names).

Tests: none - docs-only card; test_cmd is the envelope's build-only gate, so spec_lint's no-test and test_cmd warnings are deliberate.

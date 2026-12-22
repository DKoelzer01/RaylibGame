---
id: tools-and-ci.contract-scenario-self-registering
title: "A new tests/scenarios/*.cpp needs no CMake, workflow or owner-file edit: the verified self-registering chain"
kind: contract
area: tools-and-ci
topics: [scenarios, ci, build, owners]
sources: ["CMakeLists.txt:242", "src/space/scenario.h:182", "src/space/scenario.cpp:477", "tools/ci/scenario_owners.txt:8", "tools/ci/ci_plan.sh:121", "tools/ci/static_checks.sh:15", ".github/workflows/selfhosted.yml:526", "kb proposal 1631", "#3683"]
paths: [CMakeLists.txt, src/space/scenario.h, src/space/scenario.cpp, tools/ci/scenario_owners.txt, tools/ci/ci_plan.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-16 e3a757f9 lw23-kb-card-1631
status: draft
---
Adding one file tests/scenarios/<name>.cpp registers its scenario end to end: no CMake, workflow or owner-file edit, when four conditions hold.

- Build: CMakeLists.txt:242 globs tests/scenarios/*.cpp into the game target with CONFIGURE_DEPENDS.
- Registration: the SCENARIO("area/name") macro (src/space/scenario.h:182-185) declares a static ScenarioRegistrar; its constructor (src/space/scenario.cpp:477-482) pushes name, file and build function into the process-local registry (src/space/scenario.cpp:100). Selection matches each registered def's tags (src/space/scenario.cpp:145): runner discovery is the compiled-in registry, never a list file.
- Runner tags: the workflow runs fixed tag lists (.github/workflows/selfhosted.yml:526-527); a scenario carrying an existing list tag runs with no workflow edit. Static check 5 errors only when a scenario's tags match no list and it carries no local-only tag (perf visual fx light local), or match more than one list (tools/ci/static_checks.sh:15,207-237).
- Owner: tools/ci/scenario_owners.txt:8 is the prefix line covering fluid/water/frames names; static check 9 fails only when a scenario name matches no line (tools-and-ci.gotcha-scenario-owner-prefix).

Not covered: unit tests. A `#ifdef RAYLIBGAME_UNIT_TESTS` block in a tests/scenarios file is never built: the game_tests scan covers only src/engine and src/space (CMakeLists.txt, `UNIT_SCAN`), and scenario files are compiled into the game exe alone (checked 2026-12-22 f2a87f10). So a gtest cannot call a scenario's builder to pin its tags.

Exceptions:
- A new tag needs one workflow tag-list edit (tools-and-ci.recipe-new-scenario-in-ci, item 1).
- Check 5 judges tags, check 9 names: the owner prefix line does not make check 5 pass.
- tools/ci/ci_plan.sh:121-128 selects a changed scenario file's own scenarios by name, so no scenario_map.txt line is needed on the PR that adds it; the map line is what runs it on other PRs' files (recipe item 3), and a nightly-slow-listed scenario is not run by name (ci_plan.sh:123-126).

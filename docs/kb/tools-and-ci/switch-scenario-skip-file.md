---
id: tools-and-ci.switch-scenario-skip-file
title: RAYLIBGAME_SCENARIO_SKIP_FILE - names a tag or ALL selection leaves out
kind: switch
area: tools-and-ci
topics: [scenarios, env, runner, tiers]
sources: [src/space/scenario.cpp:SkipList, tools/ci/nightly_scenarios.txt, .github/workflows/selfhosted.yml, "#2121"]
paths: [src/space/scenario.cpp, tools/ci/nightly_scenarios.txt, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
Read with `getenv("RAYLIBGAME_SCENARIO_SKIP_FILE")` in `scenario.cpp:SkipList`. **Default: unset, nothing skipped.**

The value is the path of a text file: one scenario name per line, `#` starts a comment. Its names are left out of a
selection made by tag or of all scenarios; this is how the batch and affected tiers avoid the slow and quarantined
scenarios. A scenario asked for by its exact name still runs when listed (`scenario.cpp:Matching` skips only tag and `all`
matches); the run prints which names the list left out.

Who sets it: the GPU job sets it to `tools/ci/nightly_scenarios.txt` in every tier except full.

Not set on the PC or in the sandbox, so `--scenario tag:fluid` there runs the slow ones too. To copy the runner's
selection, set it to that path.

A misspelt path prints "skip list ... not found: nothing is skipped" and carries on; a misspelt name in the file is
silent.

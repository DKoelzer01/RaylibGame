---
id: tools-and-ci.gotcha-extra-scenarios-continue-on-error
title: "The extra_scenarios step is continue-on-error: its error lines are the only signal"
kind: gotcha
area: tools-and-ci
topics: [ci, scenarios, runner, workflow]
sources: [.github/workflows/selfhosted.yml, src/space/scenario.cpp, tools/ci/gpu_lock.sh, "#3893", "#4368"]
paths: [.github/workflows/selfhosted.yml, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 33c78f3e kb-ci-gotchas-1518
status: draft
---
The gpu job's step "Extra scenarios with pictures" in .github/workflows/selfhosted.yml carries continue-on-error: true, so its `exit $miss` never fails the job: the step's ::error lines are the only signal that a dispatch's extra_scenarios names produced nothing. The step runs the game under tools/ci/gpu_lock.sh into scenarios-extra.log, then requires a `scenario: <name> -> ` result line for each requested name, printing one ::error per missing name. When the selection matches nothing, the game prints its "no scenario matches" line and exits 2 (src/space/scenario.cpp); that line carries no arrow suffix, so the step's result-line grep finds nothing and the step also prints "::error::extra_scenarios: no scenario matches ... on this branch", appending the same line to the step summary. The worldgen step treats exit 2 plus that phrase as "no scenarios on this branch" and exits 0.

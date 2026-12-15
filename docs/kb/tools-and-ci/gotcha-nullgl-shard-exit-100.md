---
id: tools-and-ci.gotcha-nullgl-shard-exit-100
title: "A null-GL shard failure reporting exit 100 is step-level, not a scenario verdict"
kind: gotcha
area: tools-and-ci
topics: [ci, scenarios, null-gl, triage]
sources: [tools/ci/nogl_scenarios.sh, src/space/scenario.h, src/space/scenario.cpp, .github/workflows/pr-checks.yml, "#2137", "#2217"]
paths: [tools/ci/nogl_scenarios.sh, src/space/scenario.h, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 5598722d kb-ci-cards-3893-ai
status: draft
---
The hosted null-GL shard job (.github/workflows/pr-checks.yml) can only fail with an exit code the game or the shard script produces, and neither yields 100: the game's scenario process exits 0 for a PASS or no scenario and 1 for any other verdict (Scenario_Shutdown, src/space/scenario.h), and tools/ci/nogl_scenarios.sh exits only 0 or 1 (a failed or empty scenario list, a verdict-count mismatch, or NEW failures are exit 1; its final line is a test allowing the game's rc of 0, or 1 with only known failures). A shard failure reporting exit 100, or any other value, did not come from scenario verdicts: look at the step and runner level (artifact staging, cache, cancellation, re-run behaviour) before suspecting the PR's code. Triage should still read the step summary's "nogl: N passed, M NEW and K known failures (exit rc)" line, which carries the game's own rc.

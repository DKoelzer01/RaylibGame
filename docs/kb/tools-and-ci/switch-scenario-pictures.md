---
id: tools-and-ci.switch-scenario-pictures
title: "RAYLIBGAME_SCENARIO_PICTURES=skip|only — the selection filter that keeps perf/visual scenarios out of a step"
kind: switch
area: tools-and-ci
topics: [scenarios, runner, selection, ci]
sources: [src/space/scenario.cpp, .github/workflows/selfhosted.yml, tools/ci/nogl_scenarios.sh, "#3408", "#3902"]
paths: [src/space/scenario.cpp, .github/workflows/selfhosted.yml, tools/ci/nogl_scenarios.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 482c47f7 kb-ci-gotchas-3893-x
status: draft
---
RAYLIBGAME_SCENARIO_PICTURES filters which scenarios a selection keeps by whether they draw anything. Unset or any other value keeps everything; skip leaves out scenarios that need pictures and logs each exclusion; only runs just those. A scenario needs pictures when it declares rendering or legacy drives, carries the visual tag, or its name starts with visual/, light/ or perf/ — for example SCENARIO("light/pit-sun") in tests/scenarios/light_pit_sun.cpp qualifies by prefix. The hosted workflow's gpu drawing step sets only, because it renders frames; the PC runner sets skip for its cpu job (WSL D3D12, per a workflow comment). The hosted no-GL shards reach the same end differently: tools/ci/nogl_scenarios.sh drops those tags from its selection list. This is selection-time filtering, distinct from RAYLIBGAME_SCENARIO_NO_RENDER (switch-scenario-no-render), which skips drawing inside an already-selected run. The filter is PictureFilterKeeps, applied in Matching to both named and tag-based selections (src/space/scenario.cpp).

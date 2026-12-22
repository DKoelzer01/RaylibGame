---
id: tools-and-ci.recipe-scenario-ab-env-switch-evidence
title: "Env-switch A/B evidence over a full-world scenario: use --scenario-ab, not code_worker probe jobs"
kind: recipe
area: tools-and-ci
topics: [scenarios, env-switches, ab-testing, code_worker, machine-slot]
sources: [src/space/scenarioab.cpp:ScenarioAB_Main, tools/llm-bench/bin/testcmd.sh, src/space/main.cpp, src/engine/rivers.cpp:LakeSpillRule, tools/slot.sh, "#2436"]
paths: [src/space/scenarioab.cpp, tools/llm-bench/bin/testcmd.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 ec8041b1 kb-ci-gotchas-3893-o
status: draft
---
For A/B evidence for an env switch over a full-world scenario, use the game's own --scenario-ab mode (ScenarioAB_Main, src/space/scenarioab.cpp), not code_worker probe jobs.

1. Request a machine slot (tools/slot.sh; tools-and-ci.machine-slot) and run `game --scenario-ab NAME --ab-a "K=V" --ab-b "K=V" [--ab-runs N] [--ab-order fixed --ab-seed S] [--ab-metric NAME --ab-max-delta PCT] [--scenario-out DIR]`; unrecognised arguments pass through to every run.
2. Each side runs `game --scenario NAME --scenario-out DIR/<side><n> --scenario-no-record` under ScenarioProc_Run's 900 s per-run wall; pairs are ordered by coin unless --ab-order fixed.
3. Before each run the harness clears BOTH sides' keys to empty, so name the same key on both sides with explicit values (K=1 vs K=0): parsers vary - LakeSpillRule (src/engine/rivers.cpp) reads a leading 0 as off.
4. Read the per-metric table (A/B mean +- sd, change %) or ab.json; --ab-metric with --ab-max-delta makes it a verdict: exit 0 when |change %| <= PCT, else exit 1, or when the metric is missing on a side.

Not code_worker: tools/llm-bench/bin/testcmd.sh wraps test_cmd in `timeout 600` - below the 900 s per-run wall - and cold full-planet world generation alone takes minutes on a worker machine, so one world scenario barely fits and an A/B never does. The self-hosted runner is fast only because its warm-up caches the erosion bake (terrain.test-map-where-they-run). On a loaded machine raise RAYLIBGAME_LOAD_TIMEOUT_S (scenario default 120 s, src/space/main.cpp) so a slow first build does not trip it.

Check: test_cmd runs tools/ci/static_checks.sh with BASE=HEAD so check 18 validates the new card; it must exit 0.

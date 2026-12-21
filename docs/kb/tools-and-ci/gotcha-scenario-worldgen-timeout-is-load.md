---
id: tools-and-ci.gotcha-scenario-worldgen-timeout-is-load
title: "A --scenario planet-world job killed by the test_cmd wrapper timeout inside world generation is load, not a scenario defect"
kind: gotcha
area: tools-and-ci
topics: [scenarios, timeouts, code_worker, erosion-bake, runner]
sources: [tools/llm-bench/bin/testcmd.sh, src/space/scenario.cpp, src/engine/voxel.cpp, "20261210-120319876-42ad", "20261214-073436280-b4b6", "#3893"]
paths: [tools/llm-bench/bin/testcmd.sh, src/space/scenario.cpp, src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 df39f07e kb-ci-gotchas-3893-r
status: draft
---
A code_worker --scenario job on a planet world spends most of its wall time before the scenario's own steps run. The harness relaunches the game as a fresh process for every run (src/space/scenario.cpp builds the argument list), so world generation, including the erosion bake, runs each time; the bake reads or writes an on-disk cache file (src/engine/voxel.cpp logs 'no usable bake cache ... baking' on a miss). tools/llm-bench/bin/testcmd.sh wraps the whole test_cmd in a fixed outer timeout (the build is separate), so with several jobs on one machine a slow or cold bake can exceed it and the job ends test_timeout even though the unchanged scenario passed minutes earlier on a quieter machine. When that happens inside world generation, retry on a less loaded machine instead of redesigning or shortening the scenario; the scenario's own timeout is sim seconds (tools-and-ci.gotcha-scenario-timeout-is-sim-seconds).

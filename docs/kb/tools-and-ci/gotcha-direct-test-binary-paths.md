---
id: tools-and-ci.gotcha-direct-test-binary-paths
title: "A direct envelope's ## Test probing ./game or build/*/bin/game finds no binary in the test container"
kind: gotcha
area: tools-and-ci
topics: [direct, code_worker, envelopes, test_cmd]
sources: [tools/llm-bench/bin/testcmd.sh, tools/build_linux.sh, tools/llm-bench/worker.sh, CMakeLists.txt, docs/notes/testing.md, "#3893"]
paths: [tools/llm-bench/bin/testcmd.sh, tools/build_linux.sh, tools/llm-bench/worker.sh, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1601
status: draft
---
The ## Test line of a `kind: direct` envelope runs in the same code_worker test container as chunk jobs (tools/llm-bench/bin/testcmd.sh): tools/build_linux.sh configures with -DGAME_OUTPUT_DIR="$OUT/bin", so the game binary lands at /cache/out/bin/game, and testcmd.sh exports it as $GAME before bash -c runs the Test line. CMake's GAME_OUTPUT_DIR default (repo root, CMakeLists.txt) is overridden there, and build/check/bin/game is a local worktree preset path (docs/notes/testing.md). A Test line probing ./game or build/*/bin/game therefore never finds the binary and fails every try. What to do: write the check as `$GAME --scenario area/name`, never a path-probing loop. A Test line mentioning neither $GAME nor the unit-test binary variable is labeled KIND plain (tools/llm-bench/worker.sh), which skips the game build entirely (testcmd.sh).

---
id: tools-and-ci.gotcha-code-worker-runs-scenarios
title: code_worker can build and run a scenario test_cmd, but the #2926 refusal is flag-specific
kind: gotcha
area: tools-and-ci
topics: [code_worker, scenarios, specs]
sources: ["tools/llm-bench/bin/testcmd.sh", "CMakeLists.txt tests/scenarios glob", "#2926", "#2137"]
paths: [tools/llm-bench/bin/testcmd.sh, CMakeLists.txt, src/space/scenario.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-12 2bb2ac99 kb-tools-ci-cards-inv
status: draft
---
The older delegate rule "code_worker never compiles scenario files" (kb proposal #25, docs/delegates/protocol.md) is stale: a
test_cmd of the form `$GAME --seed 42 --scenario area/name` is a supported check. In `testcmd.sh` a command with $GAME
and a scenario is KIND scenario or mixed: it does the full game build (the scenario .cpp files are globbed into the game
exe), takes a shared lock on the GPU lock file, runs the command, and takes the verdict from `results.json` under
/run/scenario-out, or from log lines `scenario: <name> -> PASS|FAIL`; the file decides, and since the #2137 fix a
single-name run's exit code carries that verdict too: a FAIL exits 1 (`src/space/scenario.cpp`,
`return R.verdict == "PASS" ? 0 : 1;`), so the job reports tests_fail (tested by `tools/ci/nogl_scenarios.sh`, shard 1's
self-test: harness/exit-code with its failure switch on), and the exit codes are also documented in
`tools-and-ci.contract-scenario-harness`; the comment at `tools/llm-bench/bin/testcmd.sh:38-39` now says so too: a FAIL verdict exits 1, but the test command's exit code is not the verdict's (a test_cmd running the game twice or piping it can exit 0), so the verdicts in results.json or the log decide. Per the delegate that observed it (2026-12-09, not re-run): the command
runs under `timeout 600`, so a scenario's own timeout must fit (planet scenarios took 30-350 s) - a scenario that blocks
on world generation never finishes inside the 600 s test_cmd wrapper: creatures/lurker-ceiling waits with
`c.waitingFor("the chamber built (an idle world)")` (creatures_lurker.cpp) while the chamber is built in an idle
world, so the 600 s wrapper kills the run before the scenario finishes, and such a scenario's check
belongs to the CI runner shards, not to a test_cmd. Fix pattern: the scenario edit ships in the chunk, and the test_cmd
only builds - `cmake --build /cache/out/build --target game -j 4 && $TESTS --gtest_filter=...` - mentioning $TESTS keeps
the job KIND unit, so testcmd.sh builds game_tests first (its libraries are shared with the game target), which should leave the in-test_cmd game
build less to compile; whether that fits the timeout was not checked against code. `c.grab` is a no-op
without rendering so grab-based scenarios are safe headless, and the #2926 refusal (patch_mcp_notest.py) is flag-specific: it fires only on `--scenario-list`, `--help` or `--version` with no `--scenario`, `--gtest` or `--test-` present; a KIND plain test_cmd that runs no test (worker.sh labels it plain when it mentions neither $TESTS, --scenario nor $GAME) is accepted - six docs-only chunks with a `grep -q` chain test_cmd were accepted on 2026-12-12 (batch p2-122-knowledge-cards-progression-space) - and runs as `timeout 600 bash -c "$TEST_CMD"` with no build (testcmd.sh:14-15, :35). Reserve "give the chunk a real scenario or unit test" for $GAME commands with those flags.

No save file is checked in: `saves/` holds no `.sav` on staging, and a `--host` scenario makes its save at runtime -
`tests/scenarios/net_creative_fly.cpp` passes `--host saves/scenario-net-creative-fly.sav`, the file's comment saying the
game hosts (it needs a GameNetworkingSockets build; without one the scenario notes SKIP and passes). So do not list save
files in a chunk's files: they are generated, not base content.

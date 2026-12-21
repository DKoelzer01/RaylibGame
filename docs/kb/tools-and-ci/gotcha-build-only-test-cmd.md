---
id: tools-and-ci.gotcha-build-only-test-cmd
title: Build-only test_cmd: a trivial $GAME check (KIND game), not a build command
kind: gotcha
area: tools-and-ci
topics: [code_worker, ci, scenarios]
sources: ["tools/llm-bench/worker.sh", "tools/llm-bench/bin/testcmd.sh"]
paths: ["tools/llm-bench/bin/testcmd.sh"]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
For a chunk that changes tests/scenarios/*.cpp (compiled only into the game exe) whose scenario run is too long for the 600 s test kill (testcmd.sh): set test_cmd to a trivial check containing GAME, e.g. `[ -x "$GAME" ]` (the reviewer runs the scenario). worker.sh then labels the job KIND game: testcmd.sh runs the full tools/build_linux.sh WITHOUT a timeout (building --target game, compiling the scenario files); the trivial check passes under timeout 600; the verdict is the command's exit status.

Do NOT put a build command as the whole test_cmd: with no TESTS/--scenario/GAME in it, KIND plain skips the harness build and the build command runs inside `timeout 600` - too short for a cold or full build.

must_fail_on_base must be false: the check passes on the base, and mustfail.sh turns rc 0 into test_passes_on_base.

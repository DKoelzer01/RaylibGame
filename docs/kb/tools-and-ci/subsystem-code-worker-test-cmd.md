---
id: tools-and-ci.subsystem-code-worker-test-cmd
title: code_worker's test_cmd: KIND, builds, verdicts, and the spec's test names
kind: subsystem
area: tools-and-ci
topics: [code_worker, test_cmd, specs, tests]
sources: [tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, tools/llm-bench/bin/mustfail.sh, tools/llm-bench/bin/mini_agent.py, src/space/main.cpp, "#2214", "#2926", "#320"]
paths: [tools/llm-bench/worker.sh, tools/llm-bench/bin/testcmd.sh, tools/llm-bench/bin/mini_agent.py]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
1. KIND. worker.sh:187-191 reads `.test_cmd` and labels the job (a batch's combined check, :112-117, also has
   `mixed` for TESTS plus --scenario). In order: a test_cmd mentioning `TESTS` is KIND unit; else one containing
   `--scenario` is KIND scenario; else one mentioning `GAME` is KIND game; anything else (scripts, static checks) is KIND
   plain. The comment at worker.sh:185-186 adds that the verdict of a scenario run is read from results.json. KIND lands in
   task.json (:192-193), and run.sh passes it into the container (`-e KIND=`), so testcmd.sh finds it in the environment. The
   spec's wording decides the build: `"$TESTS/bin/game_tests --gtest_filter=..."` is unit, `$GAME --scenario x` is
   scenario, and `cmake --build /cache/out/build` as the whole test_cmd is plain.

   Gotcha: that quoted string is valid only as KIND-label wording, never as a runnable command. testcmd.sh:33 exports
   TESTS as the game_tests binary path itself (`TESTS="$OUT/bin/game_tests"`), so running the string as a command makes
   bash say "Not a directory" (exit 126) and the job ends tests_fail even when the code is correct. worker.sh labels any
   test_cmd mentioning TESTS as unit (:191), so the bad path lints and labels fine and fails only when run; the runnable
   shape is `$TESTS --gtest_brief=1 --gtest_filter=Suite.Test[:OtherSuite.OtherTest]`.

2. Builds (testcmd.sh). Plain needs no game build: KIND plain only truncates /run/build-last.log and takes rc=0
   (testcmd.sh:14-15), so a compile-only check is a build command run as the test_cmd itself. A unit or testwrite job
   whose shared `/cache/out/build` is warm (`$OUT/build/CMakeCache.txt` exists, :7, :16) also skips the game build
   (:18); a cold-cache unit job falls to the full build (:19). Then unit, testwrite, mixed and warm re-run
   `cmake /cache/out/build` and `cmake --build ... --target game_tests` (testcmd.sh:20-25). #2214: game_tests' sources
   are the .cpp files holding a RAYLIBGAME_UNIT_TESTS block, found at configure time, so without the re-run a file's
   first test block builds but runs 0 tests (:21-22). A spec needs no "re-run cmake" step: it is testcmd.sh's own work;
   the re-run-cmake advice in `core.recipe-unit-tests` is for a local build, where nothing configures for you. Scenario
   and mixed take the full build (:19), then open fd 9 on /gpulock/gpu.lock and take a shared lock, `flock -s -w 1200`
   (1200 s), and clear /run/scenario-out (testcmd.sh:34). Builds hold one of deweyserver's machine-wide compile slots
   (/compile-slots, tools/ci/compile_slot.sh, #2706, testcmd.sh:12-13). A failed build prints BUILD FAILED plus up to
   25 error lines, records `build_failed` in /run/rounds.tsv and exits 2 (testcmd.sh:27-32); mustfail.sh:17 turns that
   2 into 10, "it fails only to build". `timeout 600` (600 s) wraps the test command only, never the build
   (testcmd.sh:35).

3. Verdicts. See `tools-and-ci.gotcha-code-worker-runs-scenarios` and `tools-and-ci.contract-scenario-harness`. For
   scenario and mixed, exit 0 alone proves nothing: since #2137 a FAIL verdict exits 1, but a test_cmd that runs the game
   more than once (the last code wins) or pipes it can still exit 0 while a run failed, so the verdicts decide
   (comment at testcmd.sh:38-39). testcmd.sh:41-43 counts every results.json under /run/scenario-out and marks non-PASS
   ones. No results.json means the test_cmd had no --scenario-out, so :44-48 falls back to the log lines
   `scenario: <name> -> PASS|FAIL (...)`; none at all gives trc=3, "no scenario verdict". Any FAIL gives trc=1
   (:49). Unit, game and plain take the command's own exit status (:35-36, :55).

4. Compile-only patterns. `$TESTS --gtest_list_tests` mentions `$TESTS`, so worker.sh:188 labels it KIND unit, and it
   exits 0 on the base, so `must_fail_on_base` must be false: mustfail.sh:13 runs the same testcmd.sh on the base, rc 0
   becomes exit 11 (:15-16), `test_passes_on_base` (mustfail.sh:4-5). The #2926 refusal does not fire on it:
   patch_mcp_notest.py:1-12 refuses `--scenario-list`, `--help` and `--version` only when no `--scenario`, `--gtest` or
   `--test-` is present, and this command contains `--gtest`. `$GAME --test-netproto` is a direct C++ hook, not gtest
   (main.cpp:634, #320 - no window, no world; it exits 0/1 on the verdict, NetProto_Test() at netproto.cpp:687); worker.sh:190
   sees `$GAME`, so KIND game -> the full build (testcmd.sh:19).

5. The spec's test names. run.sh (container_env) passes `STRICT_TESTS="${STRICT_TESTS:-1}"` into the container, so
   strict checks are on by default; STRICT_TESTS is not per-job settable - run.sh passes it from its own environment.
   mini_agent.py:59-60 extracts TEST and SCENARIO names from the spec text; a name not in the base (:61-62,
   git grep :192-196) must appear in the diff's added lines (:198-210) or the job ends `tests_missing`; a spec asking
   for tests without naming them needs at least one added test line (:63-64, :208-209). worker.sh:194-198 appends the
   model-rules block (worker-rules.md) to every spec except a docs-only job (all files under docs/, #3943), and
   mini_agent.py strips that block's text from the spec before extracting names (#3943), so quoting its example tokens in
   a spec no longer holds the chunk to them.

Refinement (mini_agent.py, code-verified 2026-12-12): the bare regex at :63-64 is `TEST|SCENARIO|\bdef test_|unittest`,
and it sets wants_new even when the spec names no test - the word `unittest` in prose about a python test, or an
uppercase TEST or SCENARIO inside a quoted anchor, triggers it. In that case :208 requires the diff's added lines to
contain at least one line matching `TEST(_F)?\(|SCENARIO\(|def test_`; a python unittest file whose methods are written
`def test_<name>` satisfies it. Practical rule: a python tool-test chunk passes the strict check by pinning its
`def test_` method names in the spec; a spec that merely mentions `unittest` without the diff adding `def test_` lines
ends tests_missing.

See also: `tools-and-ci.gotcha-code-worker-runs-scenarios`, `tools-and-ci.contract-scenario-harness`,
`tools-and-ci.invariant-cmake-globs`, `tools-and-ci.gotcha-must-fail-tooling-tests`, `core.recipe-unit-tests`.

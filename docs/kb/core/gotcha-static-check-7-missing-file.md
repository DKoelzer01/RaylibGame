---
id: core.gotcha-static-check-7-missing-file
title: A file listed in tools/ci/sim_integer_files.txt that does not exist fails static check 7
kind: gotcha
area: core
topics: [ci, static-checks, determinism]
sources: [tools/ci/static_checks.sh, tools/ci/sim_integer_files.txt, "#1015"]
paths: [tools/ci/static_checks.sh, tools/ci/sim_integer_files.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-15 4ecf5285 kb-core-triage-3893e
status: draft
---
Static check 7 in tools/ci/static_checks.sh reads tools/ci/sim_integer_files.txt line by line. An entry whose file is absent on disk is an error, "is listed but missing", and the check continues with the next entry: the float/libm scan is skipped for that one. Consequence for code_worker specs: a chunk may not pre-register a file its own batch does not create. Each part registers the files it adds, in the batch that adds them, and before registering, check the file exists in the change. So a listed-but-missing file fails check 7 with the missing-file error, and its float scan does not run. The scan itself stops at the first line starting `#ifdef RAYLIBGAME_UNIT_TESTS` and strips `//` comments, so floats inside a unit-test block are fine (core.integer-sim-files).

Test: the chunk's only check is that the file exists: `test -f docs/kb/core/gotcha-static-check-7-missing-file.md`. It fails on the base (the file is new), so set must_fail_on_base=true.

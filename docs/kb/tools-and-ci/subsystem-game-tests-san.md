---
id: tools-and-ci.subsystem-game-tests-san
title: "game_tests_san: the ASan and UBSan unit-test target"
kind: subsystem
area: tools-and-ci
topics: [tests, sanitizers, nightly]
sources: [CMakeLists.txt, tools/ci/sanitizer_run.sh, .github/workflows/selfhosted.yml, "#3526", "#3589", "kb proposal 2046"]
paths: [CMakeLists.txt, tools/ci/sanitizer_run.sh, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-22 8750aac5 kb-cards-1222 (coordinator-22)
status: draft
---
`game_tests_san` (CMakeLists.txt, #3526) builds the unit-test sources with `-fsanitize=address,undefined`. It is EXCLUDE_FROM_ALL: build it by name, `cmake --build <dir> --target game_tests_san`. The binary lands in `GAME_OUTPUT_DIR`.

The nightly run is the `sanitizer` job of .github/workflows/selfhosted.yml (schedule only), which calls `tools/ci/sanitizer_run.sh` under `compile_slot.sh` (#3589). The script makes its own Release headless build in `build/ci-san`, sets `ASAN_OPTIONS` and `UBSAN_OPTIONS` to `halt_on_error=1:print_stacktrace=1`, and excludes the `Suite.Name` lines of `tools/ci/known_failures.txt` from the filter. Running the binary by hand sets none of this: export the two variables yourself.

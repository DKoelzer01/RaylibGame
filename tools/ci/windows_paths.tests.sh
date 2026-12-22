#!/bin/bash
# Tests for tools/ci/windows_paths.sh: which changed files make a PR run the hosted Windows job.
#   bash tools/ci/windows_paths.tests.sh      exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
fail=0
# wanted output, changed files (newlines as \n)
check() { local want=$1 body=$2 got
    got=$(printf '%b' "$body" | bash "$root/tools/ci/windows_paths.sh")
    if [ "$got" = "$want" ]; then echo "ok   $want: $body"; else echo "FAIL '$body': got '$got', wanted '$want'"; fail=1; fi; }

for f in src/space/main.cpp tests/saves/a.sav third_party/imgui/imgui.cpp cmake/game_version.cmake resources/data/items.txt \
    assets/models/x/x.obj tools/llm/llmrun.cpp tools/structplans/system.txt CMakeLists.txt sub/CMakeLists.txt \
    CMakePresets.json .gitattributes elsewhere/a.h elsewhere/a.cpp .github/workflows/pr-checks.yml tools/build_gns.sh \
    tools/test_crash_log.sh tools/ci/fetch_deps.sh tools/ci/gtest_filter.sh tools/ci/known_gtest_failures.txt \
    tools/ci/windows_paths.sh; do
    check true "$f\n"
done
for f in README.md docs/notes/decisions.md tools/delegate.sh tools/ci/static_checks.sh tools/ci/gtest_filter.tests.sh \
    .github/workflows/selfhosted.yml .claude/hooks/x.py run_server.bat tools/srcgen.py docs/src/x.txt; do
    check false "$f\n"
done
check false 'docs/a.md\ntools/delegate.sh\n'
check true 'docs/a.md\nsrc/space/main.cpp\ntools/delegate.sh\n'
check true 'docs/a.md\r\nsrc/space/main.cpp\r\n'
check true '' # no file list: run the job
check true '\n'
exit $fail

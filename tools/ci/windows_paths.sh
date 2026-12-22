#!/bin/bash
# Does a PR's diff need the hosted Windows job (pr-checks.yml)? Reads the changed files, one per line, on stdin and prints
# "true" or "false". An empty list (no diff to judge) is "true": the job runs when in doubt. Pushes, the nightly and manual
# runs don't ask. Keep the list in step with what the job builds, runs and reads (from the repo root).
#   git diff --name-only --no-renames <base> HEAD | bash tools/ci/windows_paths.sh
files=$(tr -d '\r')
pattern='^(src|tests|third_party|cmake|resources|assets|tools/llm|tools/structplans)/'
pattern+='|(^|/)CMakeLists\.txt$|^CMakePresets\.json$|^\.gitattributes$'
pattern+='|\.(c|cc|cpp|cxx|h|hh|hpp|inl|rc|cmake)$'
pattern+='|^\.github/workflows/pr-checks\.yml$'
pattern+='|^tools/(build_gns|test_crash_log)\.sh$'
pattern+='|^tools/ci/(fetch_deps\.sh|gtest_filter\.sh|known_gtest_failures\.txt|windows_paths\.sh)$'
if [ -z "$files" ] || grep -qE "$pattern" <<< "$files"; then echo true; else echo false; fi

#!/bin/bash
# Grep-based checks for the fifth-shard / S0 warm-up edits in selfhosted.yml (#5455).
set -u
WF=.github/workflows/selfhosted.yml
fail=0
check() { # check <description> <command...>
  local desc="$1"; shift
  if "$@"; then echo "ok: $desc"; else echo "FAIL: $desc"; fail=1; fi
}
check "no position cut (NR % 5)" bash -c "! grep -q 'NR % 5' '$WF'"
check "uses fifth_select.sh \"\$d\"" grep -qF '"$GITHUB_WORKSPACE/tools/ci/fifth_select.sh" "$d"' "$WF"
check "uses \$GITHUB_WORKSPACE for s0_report.txt" grep -qF '"$GITHUB_WORKSPACE/tools/ci/s0_report.txt"' "$WF"
check "uses \$GITHUB_WORKSPACE for fifth_additions.sh" grep -qF '"$GITHUB_WORKSPACE/tools/ci/fifth_additions.sh"' "$WF"
# No relative tools/ path in a step running in the RUN folder (no tools/ there); comment lines ignored.
check "RUN-folder steps use no relative tools/ path" awk '/^      - name:/ { in_run=0 } /working-directory: \$\{\{ env\.RUN \}\}/ { in_run=1; next } in_run && $0 !~ /^[[:space:]]*#/ && $0 ~ /(^|[[:space:]])"?tools\// { bad=1 } END { exit bad }' "$WF"
check "reports fifth sizes" grep -q 'fifth sizes' "$WF"
check "summary: S0 scenarios run in the s0 job" grep -qF 'S0 scenarios run in the s0 job' "$WF"
check "summary: no 'S0 + affected'" bash -c "! grep -qF 'S0 + affected' '$WF'"
# Warm-up in the s0 job: after its Build step, before S0 build.
s0_start=$(grep -n '^  s0:' "$WF" | head -1 | cut -d: -f1)
build_line=$(awk -v s="$s0_start" 'NR > s && /- name: Build$/ { print NR; exit }' "$WF")
warm_line=$(awk -v s="$s0_start" 'NR > s && /Warm the erosion bake/ { print NR; exit }' "$WF")
s0build_line=$(awk -v s="$s0_start" 'NR > s && /- name: S0 build/ { print NR; exit }' "$WF")
check "s0 job has Build, warm-up, S0 build" test -n "$build_line$warm_line$s0build_line"
check "warm-up after Build and before S0 build" test "$build_line" -lt "$warm_line" -a "$warm_line" -lt "$s0build_line"
runfolder_line=$(awk -v s="$s0_start" 'NR > s && /- name: Run folder$/ { print NR; exit }' "$WF")
check "s0 job has Run folder" test -n "$runfolder_line"
check "Run folder before warm-up" test "$runfolder_line" -lt "$warm_line"
# Plan job checkout: full history (fetch-depth: 0) with a blob-less partial clone.
plan_start=$(grep -n '^  plan:' "$WF" | head -1 | cut -d: -f1)
check "plan checkout uses full history (fetch-depth: 0, filter: blob:none)" awk -v s="$plan_start" 'NR > s && /fetch-depth: 0/ { d=1 } NR > s && /filter: blob:none/ { f=1 } NR > s && /^[[:space:]]*- name: Plan$/ { exit } NR > s && /^  package:/ { exit } END { exit !(d && f) }' "$WF"
check "s0 job runs on schedule runs (no schedule exclusion)" bash -c "! sed -n '/^  s0:/,/^    runs-on:/p' '$WF' | grep -q \"github.event_name != 'schedule'\""
# s0 job timeout is 180 (between the s0: header and its first step).
check "s0 job timeout-minutes: 180" awk -v s="$s0_start" 'NR > s && /timeout-minutes: 180/ { found=1; exit } NR > s && /steps:/ { exit } END { exit !found }' "$WF"
exit "$fail"

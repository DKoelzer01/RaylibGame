#!/usr/bin/env bash
set -u
# Self-test for ci_plan.sh's batch_affected (#5455) with a fake gh backed by files. No network.
failures=0
check() { if [ "$2" != "$3" ]; then printf 'FAIL: %s (expected %s, got %s)\n' "$1" "$2" "$3" >&2; failures=$((failures + 1)); fi; }
make_fake_gh() {
    mkdir -p "$FAKE_BIN" "$FAKE_GH_DIR"
    cat >"$FAKE_BIN/gh" <<'EOF'
#!/usr/bin/env bash
set -u
if [ "${1:-}" = "api" ]; then
    case "${2:-}" in
        *actions/workflows/selfhosted.yml/runs*) [ -f "$FAKE_GH_DIR/runs.txt" ] && cat "$FAKE_GH_DIR/runs.txt"; exit 0 ;;
        *commits/*/statuses*) exit 0 ;;
    esac
fi
exit 1
EOF
    chmod +x "$FAKE_BIN/gh"
}
setup_repo() {
    cd "$WORK" || exit 1
    git init -q; git config user.email "test@example.invalid"; git config user.name "Test"
    mkdir -p tools/ci tests/scenarios src
    cp "$SRC/tools/ci/ci_plan.sh" tools/ci/ci_plan.sh
    cp "$SRC/tools/ci/nightly_scenarios.txt" tools/ci/nightly_scenarios.txt
    cp "$SRC/tools/ci/quarantine_list.sh" tools/ci/quarantine_list.sh
    printf 'DEFAULT | tag:world\n^src/foo\\.cpp$ | my/scenario\n^src/all\\.cpp$ | ALL\n' >tools/ci/scenario_map.txt
    printf 'int foo;\n' >src/foo.cpp
    printf 'int all;\n' >src/all.cpp
    printf 'SCENARIO("my/scenario") {}\n' >tests/scenarios/foo.cpp
    git add -A; git commit -qm c1; c1=$(git rev-parse HEAD)
    printf 'int foo = 1;\n' >src/foo.cpp; printf 'int all = 1;\n' >src/all.cpp; git add src/foo.cpp src/all.cpp; git commit -qm c2; c2=$(git rev-parse HEAD)
    for i in $(seq 3 31); do printf 'x%s\n' "$i" >>docs.txt; git add docs.txt; git commit -qm "c$i"; done
}
run_plan() {
    : >"$WORK/out.txt"; : >"$WORK/summary.txt"
    EVENT=workflow_dispatch REF=refs/heads/staging TIER_INPUT=batch INTEGRATION=staging \
        GITHUB_REPOSITORY=test/repo GITHUB_RUN_ID=999 GITHUB_OUTPUT="$WORK/out.txt" \
        GITHUB_STEP_SUMMARY="$WORK/summary.txt" PATH="$FAKE_BIN:$PATH" \
        bash tools/ci/ci_plan.sh >/dev/null
    grep '^batch_affected=' "$WORK/out.txt" | cut -d= -f2-
}
run_affected() {
    : >"$WORK/out.txt"; : >"$WORK/summary.txt"
    EVENT=workflow_dispatch REF=refs/heads/pr-branch TIER_INPUT=affected INTEGRATION=staging \
        GITHUB_REPOSITORY=test/repo GITHUB_RUN_ID=1000 GITHUB_OUTPUT="$WORK/out.txt" \
        GITHUB_STEP_SUMMARY="$WORK/summary.txt" PATH="$FAKE_BIN:$PATH" \
        bash tools/ci/ci_plan.sh >/dev/null
    grep '^scenarios=' "$WORK/out.txt" | cut -d= -f2-; grep '^server=' "$WORK/out.txt" | cut -d= -f2-
}
SRC="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; export FAKE_GH_DIR
make_fake_gh; setup_repo
printf '%s 42 failure\n' "$c1" >"$FAKE_GH_DIR/runs.txt"
check "ALL file plus named file keeps named scenario in batch_affected" "ALL,my/scenario" "$(run_plan)"
printf '%s 43 cancelled\n%s 42 failure\n' "$c2" "$c1" >"$FAKE_GH_DIR/runs.txt"
check "newest run cancelled: range starts at the run before it" "ALL,my/scenario" "$(run_plan)"
printf '%s 999 success\n' "$c1" >"$FAKE_GH_DIR/runs.txt"
check "no finished run gives empty batch_affected" "" "$(run_plan)"
if grep -q 'batch_affected range unknown: no finished batch run found' "$WORK/summary.txt"; then got=present; else got=missing; fi
check "summary has its own unknown-range line" "present" "$got"
# Affected-tier cases against the real map (the ones above use a fake map).
cd "$WORK"
cp "$SRC/tools/ci/scenario_map.txt" tools/ci/scenario_map.txt
rm -rf "$WORK/origin.git"; git clone --bare -q . "$WORK/origin.git"; git remote add origin "$WORK/origin.git"; git checkout -qb staging; git add tools/ci/scenario_map.txt; git commit -qm real-map; git push -q origin staging; base=$(git rev-parse HEAD); : >"$FAKE_GH_DIR/runs.txt"
# Join scripts select SERVER only: no tag:world scenario (must_fail_on_base=true).
printf '# test_join\n' >tools/test_join.sh; git add tools/test_join.sh; git commit -qm test-join; mapfile -t affected_out < <(run_affected); check "test_join.sh scenarios" "" "${affected_out[0]}"; check "test_join.sh server" "true" "${affected_out[1]}"; git reset --hard -q "$base"
printf '# join_verdict\n' >tools/join_verdict.sh; git add tools/join_verdict.sh; git commit -qm join-verdict; mapfile -t affected_out < <(run_affected); check "join_verdict.sh scenarios" "" "${affected_out[0]}"; check "join_verdict.sh server" "true" "${affected_out[1]}"; git reset --hard -q "$base"
if [ "$failures" -eq 0 ]; then printf 'all tests passed\n'; exit 0; fi
printf '%s test(s) failed\n' "$failures" >&2; exit 1

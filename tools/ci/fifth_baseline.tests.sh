#!/usr/bin/env bash
set -u

# Self-test for fifth_baseline.sh with a fake gh backed by files.
# No network: the fake gh only reads/writes $FAKE_GH_DIR.

failures=0

check() {
    # $1 = description, $2 = expected, $3 = actual
    if [ "$2" != "$3" ]; then
        printf 'FAIL: %s (expected %s, got %s)\n' "$1" "$2" "$3" >&2
        failures=$((failures + 1))
    fi
}

# Record a status on a commit without going through the script's record
# (which would need a real sha mapping); write directly to the fake store.
# $1 = sha, $2 = context, $3 = state
seed_status() {
    printf '%s %s\n' "$2" "$3" | cat - "$FAKE_GH_DIR/$1.statuses" >"$FAKE_GH_DIR/$1.tmp" 2>/dev/null \
        || printf '%s %s\n' "$2" "$3" >"$FAKE_GH_DIR/$1.tmp"
    mv "$FAKE_GH_DIR/$1.tmp" "$FAKE_GH_DIR/$1.statuses"
}

# Create a fake gh that:
# - GET statuses: cat $FAKE_GH_DIR/<sha>.statuses
# - POST: prepend the new "context state" line and log the call.
make_fake_gh() {
    mkdir -p "$FAKE_GH_DIR"
    cat >"$FAKE_BIN/gh" <<'EOF'
#!/usr/bin/env bash
set -u
if [ "${1:-}" = "api" ] && [ "${2:-}" = "-X" ]; then
    # POST: gh api -X POST "repos/$repo/statuses/$sha" -f context=... -f state=... -f description=...
    url="${4:-}"
    sha="${url##*/}"
    context=""; state=""
    shift 4
    while [ "$#" -ge 2 ]; do
        case "$1" in
            -f)
                case "$2" in
                    context=*) context="${2#context=}" ;;
                    state=*) state="${2#state=}" ;;
                esac
                shift 2
                ;;
            *) shift ;;
        esac
    done
    printf '%s %s\n' "$context" "$state" | cat - "$FAKE_GH_DIR/$sha.statuses" >"$FAKE_GH_DIR/$sha.tmp" 2>/dev/null \
        || printf '%s %s\n' "$context" "$state" >"$FAKE_GH_DIR/$sha.tmp"
    mv "$FAKE_GH_DIR/$sha.tmp" "$FAKE_GH_DIR/$sha.statuses"
    printf 'POST %s context=%s state=%s\n' "$sha" "$context" "$state" >>"$FAKE_GH_DIR/calls.log"
    exit 0
fi
if [ "${1:-}" = "api" ]; then
    # GET: log every call, then serve runs or statuses from $FAKE_GH_DIR.
    url="${2:-}"
    printf 'GET %s\n' "$url" >>"$FAKE_GH_DIR/calls.log"
    case "$url" in
        *"/actions/workflows/selfhosted.yml/runs"*)
            if [ -f "$FAKE_GH_DIR/runs.txt" ]; then
                cat "$FAKE_GH_DIR/runs.txt"
            fi
            exit 0
            ;;
    esac
    path="${url#*commits/}"
    sha="${path%%/*}"
    if [ -f "$FAKE_GH_DIR/$sha.statuses" ]; then
        cat "$FAKE_GH_DIR/$sha.statuses"
    fi
    exit 0
fi
exit 1
EOF
    chmod +x "$FAKE_BIN/gh"
}

# Write runs.txt from "$1 $2 ..." pairs: sha then created_at, newest first.
seed_runs() {
    printf '%s\n' "$@" >"$FAKE_GH_DIR/runs.txt"
}

setup_repo() {
    mkdir -p "$FAKE_GH_DIR"
    : >"$FAKE_GH_DIR/runs.txt"
    : >"$FAKE_GH_DIR/calls.log"
    cd "$WORK" || exit 1
    git init -q
    git config user.email "test@example.invalid"
    git config user.name "Test"
    printf 'one\n' >file.txt && git add file.txt && git commit -qm "c1"
    c1=$(git rev-parse HEAD)
    printf 'two\n' >>file.txt && git add file.txt && git commit -qm "c2"
    c2=$(git rev-parse HEAD)
    printf 'three\n' >>file.txt && git add file.txt && git commit -qm "c3"
    c3=$(git rev-parse HEAD)
}

WORK=$(mktemp -d)
FAKE_GH_DIR="$WORK/fake"
FAKE_BIN="$WORK/bin"
mkdir -p "$FAKE_BIN"
export FAKE_GH_DIR
make_fake_gh
export PATH="$FAKE_BIN:$PATH"
SCRIPT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/fifth_baseline.sh"
ROOTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

setup_repo

# c1 is the baseline.
seed_runs "$c3 2026-01-03T00:00:00Z" "$c2 2026-01-02T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
seed_status "$c1" "self-hosted/passed" "success"

# next prints 2 when fifths 0,1 are green on c3 and 2..4 missing.
seed_status "$c3" "self-hosted/fifth-0" "success"
seed_status "$c3" "self-hosted/fifth-1" "success"
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 2 with 0,1 green on c3" "2" "$out"
check "next exits 0 with 0,1 green on c3" "0" "$rc"

# Red 2 on c3: never-run 3,4 still win, so next prints 3; ready exits 1.
seed_status "$c3" "self-hosted/fifth-2" "failure"
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 3 (never-run beats red on 2)" "3" "$out"
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready c3 exits 1 with red on c3" "1" "$rc"

# Green only on the baseline commit c1 does not count: with 0,1,2 green
# after the baseline, next must still print 3, not skip past it.
seed_status "$c3" "self-hosted/fifth-2" "success"
seed_status "$c1" "self-hosted/fifth-3" "success"
seed_status "$c1" "self-hosted/fifth-4" "success"
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 3 (green only on baseline ignored)" "3" "$out"

# ready c3 exits 0 once all five are green on c2/c3 after c1.
seed_status "$c2" "self-hosted/fifth-3" "success"
seed_status "$c3" "self-hosted/fifth-4" "success"
seed_status "$c2" "self-hosted/fifth-2" "success"
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready c3 exits 0 once all five green after baseline" "0" "$rc"

# next prints nothing and exits 1 when all five are green.
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints nothing when all five green" "" "$out"
check "next exits 1 when all five green" "1" "$rc"

# record posts context self-hosted/fifth-3 with state success for green
# and failure for red.
: >"$FAKE_GH_DIR/calls.log"
bash "$SCRIPT" record "$c3" 3 green; rc=$?
check "record green exits 0" "0" "$rc"
bash "$SCRIPT" record "$c3" 3 red; rc=$?
check "record red exits 0" "0" "$rc"
check "record posts fifth-3 success then failure" \
    "POST $c3 context=self-hosted/fifth-3 state=success
POST $c3 context=self-hosted/fifth-3 state=failure" \
    "$(cat "$FAKE_GH_DIR/calls.log")"

# record with k=5 exits 2.
bash "$SCRIPT" record "$c3" 5 green; rc=$?
check "record with k=5 exits 2" "2" "$rc"

# The record red above took fifth-3 back after all five were green:
# ready is non-zero again and next names it.
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready c3 exits 1 after later red on fifth-3" "1" "$rc"
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 3 after later red on fifth-3" "3" "$out"
check "next exits 0 after later red on fifth-3" "0" "$rc"

# (a) Oldest deciding result among non-green: red 0 on c3, red 1 on c2,
# 2-4 green on c3 -> next prints 1 (position of c2 is older than c3).
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
seed_runs "$c3 2026-01-03T00:00:00Z" "$c2 2026-01-02T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
seed_status "$c1" "self-hosted/passed" "success"
seed_status "$c3" "self-hosted/fifth-0" "failure"
seed_status "$c2" "self-hosted/fifth-1" "failure"
for k in 2 3 4; do seed_status "$c3" "self-hosted/fifth-$k" "success"; done
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 1 (oldest deciding non-green)" "1" "$out"
check "next exits 0 for oldest deciding non-green" "0" "$rc"

# (b) No baseline, runs.txt empty: five greens on c3 -> ready 0, next exits 1.
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
: >"$FAKE_GH_DIR/runs.txt"
for k in 0 1 2 3 4; do seed_status "$c3" "self-hosted/fifth-$k" "success"; done
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next exits 1 with no baseline and empty runs" "1" "$rc"
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready exits 0 with no baseline and empty runs" "0" "$rc"

# Runs list only c1,c2: all five green on c2, fifth-0 failure on head c3
# -> ready 1 (c2 greens count, but head failure decides for fifth 0).
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
seed_runs "$c2 2026-01-02T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
for k in 0 1 2 3 4; do seed_status "$c2" "self-hosted/fifth-$k" "success"; done
seed_status "$c3" "self-hosted/fifth-0" "failure"
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready exits 1 with fifth-0 failure on head and greens on c2" "1" "$rc"

# Runs list only c1,c2: fifths 0-3 green on c2 and fifth-4 green on head
# c3 -> ready 0 (target sha counts without a run_created entry).
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
seed_runs "$c2 2026-01-02T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
for k in 0 1 2 3; do seed_status "$c2" "self-hosted/fifth-$k" "success"; done
seed_status "$c3" "self-hosted/fifth-4" "success"
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready exits 0 with fifths 0-3 on c2 and fifth-4 on head" "0" "$rc"

# No baseline: greens on c3, then a main.cpp change on a new head -> ready 0
# (not stale) and summary reports the ALL-mapped change.
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
for k in 0 1 2 3 4; do seed_status "$c3" "self-hosted/fifth-$k" "success"; done
mkdir -p src/space
printf 'int main() {}\n' >src/space/main.cpp && git add src/space/main.cpp && git commit -qm "main.cpp change"
head_sha=$(git rev-parse HEAD)
seed_runs "$c3 2026-01-03T00:00:00Z"
summary="$WORK/summary.txt"; : >"$summary"
GITHUB_STEP_SUMMARY="$summary" bash "$SCRIPT" ready "$head_sha"; rc=$?
check "ready exits 0 after main.cpp change with greens on c3" "0" "$rc"
if ! grep -qF "1 changes mapped to ALL since fifth 0's green" "$summary"; then
    printf 'FAIL: summary missing ALL-change line (got: %s)\n' "$(cat "$summary")" >&2; failures=$((failures + 1))
fi

# (c) 300+ commits, baseline on oldest, five fifths green on HEAD, runs
# lists only HEAD and baseline: next exits 1 with <100 gh calls.
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
for i in $(seq 1 300); do printf '%s\n' "$i" >>file.txt; git add file.txt; git commit -qm "filler $i"; done
head_sha=$(git rev-parse HEAD)
seed_runs "$head_sha 2026-01-03T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
seed_status "$c1" "self-hosted/passed" "success"
for k in 0 1 2 3 4; do seed_status "$head_sha" "self-hosted/fifth-$k" "success"; done
: >"$FAKE_GH_DIR/calls.log"
out=$(HEAD_SHA="$head_sha" bash "$SCRIPT" next); rc=$?
check "next exits 1 on 300+ commits with all green" "1" "$rc"
check "next prints nothing on 300+ commits with all green" "" "$out"
calls=$(wc -l <"$FAKE_GH_DIR/calls.log")
if [ "$calls" -ge 100 ]; then printf 'FAIL: calls.log has %s lines, expected <100\n' "$calls" >&2; failures=$((failures + 1)); fi

# (d) c3 edits scenario_map.txt (ALL): fifths 0-3 green on c2 go stale,
# fifth-4 green on c3 -> 0-3 stale, ready 1, next prints 0.
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
mkdir -p tools/ci
cp "$ROOTDIR/tools/ci/scenario_map.txt" tools/ci/scenario_map.txt
printf '# stale test\n' >>tools/ci/scenario_map.txt
git add tools/ci/scenario_map.txt && git commit -qm "c3 scenario_map"
c3=$(git rev-parse HEAD)
seed_runs "$c3 2026-01-03T00:00:00Z" "$c2 2026-01-02T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
seed_status "$c1" "self-hosted/passed" "success"
for k in 0 1 2 3; do seed_status "$c2" "self-hosted/fifth-$k" "success"; done
seed_status "$c3" "self-hosted/fifth-4" "success"
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready c3 exits 1 with stale 0-3" "1" "$rc"
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 0 with stale 0-3" "0" "$out"

# The script is committed 100644: call sites must test -f and run it as bash, never -x.
chmod -x "$SCRIPT"
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "bash runs the script without the exec bit" "0" "$out"
chmod +x "$SCRIPT"
if [ -z "$ROOTDIR" ] || [ ! -f "$ROOTDIR/tools/ci/ci_plan.sh" ] || [ ! -f "$ROOTDIR/.github/workflows/selfhosted.yml" ]; then
    printf 'FAIL: call-site check needs repo root and both files (ROOTDIR=%s)\n' "$ROOTDIR" >&2; failures=$((failures + 1))
elif grep -n -- '-x.*fifth_baseline' "$ROOTDIR/tools/ci/ci_plan.sh" "$ROOTDIR/.github/workflows/selfhosted.yml" > /dev/null; then
    printf 'FAIL: a call site tests -x on fifth_baseline.sh\n' >&2; failures=$((failures + 1))
fi

# Real merges: count 3 (two merges plus one regular commit).
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
mkdir -p tools/ci
cp "$ROOTDIR/tools/ci/scenario_map.txt" tools/ci/scenario_map.txt
git add tools/ci/scenario_map.txt && git commit -qm "scenario map"
S=$(git rev-parse HEAD)
for k in 0 1 2 3 4; do seed_status "$S" "self-hosted/fifth-$k" "success"; done
seed_runs "$S 2026-01-03T00:00:00Z"
branch=$(git symbolic-ref --short HEAD)
git checkout -q -b feat1
mkdir -p src/space src/engine
printf 'int main() {}\n' >src/space/main.cpp && git add src/space/main.cpp && git commit -qm "main change"
printf 'x\n' >src/engine/dvec3.cpp && git add src/engine/dvec3.cpp && git commit -qm "dvec3 change"
git checkout -q "$branch"
git merge -q --no-ff -m "merge feat1" feat1
mkdir -p src/engine/utils
printf 'x\n' >src/engine/utils/foo.cpp && git add src/engine/utils/foo.cpp && git commit -qm "utils change"
git checkout -q -b feat2
printf 'int main() { return 0; }\n' >src/space/main.cpp && git add src/space/main.cpp && git commit -qm "main change again"
git checkout -q "$branch"
git merge -q --no-ff -m "merge feat2" feat2
head_sha=$(git rev-parse HEAD)
summary="$WORK/summary.txt"; : >"$summary"
GITHUB_STEP_SUMMARY="$summary" bash "$SCRIPT" ready "$head_sha"; rc=$?
check "ready exits 0 with real merges" "0" "$rc"
if ! grep -qF "3 changes mapped to ALL since fifth 0's green" "$summary"; then
    printf 'FAIL: summary missing 3 ALL-change line (got: %s)\n' "$(cat "$summary")" >&2; failures=$((failures + 1))
fi

# Baseline still reports: passed baseline on c1, greens on c3, head main.cpp change.
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
seed_runs "$c3 2026-01-03T00:00:00Z" "$c2 2026-01-02T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
seed_status "$c1" "self-hosted/passed" "success"
for k in 0 1 2 3 4; do seed_status "$c3" "self-hosted/fifth-$k" "success"; done
mkdir -p src/space
printf 'int main() {}\n' >src/space/main.cpp && git add src/space/main.cpp && git commit -qm "main.cpp change"
head_sha=$(git rev-parse HEAD)
summary="$WORK/summary.txt"; : >"$summary"
GITHUB_STEP_SUMMARY="$summary" bash "$SCRIPT" ready "$head_sha"; rc=$?
check "ready exits 0 with baseline and main.cpp change" "0" "$rc"
if ! grep -qF "1 changes mapped to ALL since fifth 0's green" "$summary"; then
    printf 'FAIL: summary missing 1 ALL-change line with baseline (got: %s)\n' "$(cat "$summary")" >&2; failures=$((failures + 1))
fi

# Fresh repo: fifths green on c2, then a cmake/x.cmake commit as c3 ->
# greens on c2 are stale, ready exits 1 and next prints 0.
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
seed_runs "$c3 2026-01-03T00:00:00Z" "$c2 2026-01-02T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
seed_status "$c1" "self-hosted/passed" "success"
for k in 0 1 2 3 4; do seed_status "$c2" "self-hosted/fifth-$k" "success"; done
mkdir -p cmake
printf '# cmake change\n' >cmake/x.cmake && git add cmake/x.cmake && git commit -qm "cmake/x.cmake change"
c3=$(git rev-parse HEAD)
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready c3 exits 1 with stale greens on c2 after cmake/x.cmake change" "1" "$rc"
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 0 with stale greens on c2 after cmake/x.cmake change" "0" "$out"

# Fail-closed is_stale: a fake git whose `diff` fails makes greens on c2
# not count for head c3 (real git: ready 0), and writes the reason.
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
seed_runs "$c3 2026-01-03T00:00:00Z" "$c2 2026-01-02T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
for k in 0 1 2 3 4; do seed_status "$c2" "self-hosted/fifth-$k" "success"; done
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready exits 0 with greens on c2 and real git" "0" "$rc"
REAL_GIT=$(command -v git)
mkdir -p "$WORK/fake-git"
cat >"$WORK/fake-git/git" <<EOF
#!/usr/bin/env bash
if [ "\${1:-}" = diff ]; then exit 128; fi
exec "$REAL_GIT" "\$@"
EOF
chmod +x "$WORK/fake-git/git"
summary="$WORK/summary.txt"; : >"$summary"
PATH="$WORK/fake-git:$PATH" GITHUB_STEP_SUMMARY="$summary" bash "$SCRIPT" ready "$c3"; rc=$?
check "ready exits 1 when git diff fails" "1" "$rc"
if ! grep -qF "is_stale: git diff $c2..$c3 failed" "$summary"; then
    printf 'FAIL: summary missing git-diff stale line (got: %s)\n' "$(cat "$summary")" >&2; failures=$((failures + 1))
fi

# Fail-closed is_stale: a copy of the script with no fifth_stale_files.txt
# beside it makes greens on c2 not count; next prints 0 and the reason
# goes to stderr when GITHUB_STEP_SUMMARY is unset (never stdout).
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
seed_runs "$c3 2026-01-03T00:00:00Z" "$c2 2026-01-02T00:00:00Z" "$c1 2026-01-01T00:00:00Z"
for k in 0 1 2 3 4; do seed_status "$c2" "self-hosted/fifth-$k" "success"; done
mkdir -p "$WORK/isolated"
cp "$SCRIPT" "$WORK/isolated/fifth_baseline.sh"
summary="$WORK/summary.txt"; : >"$summary"
GITHUB_STEP_SUMMARY="$summary" bash "$WORK/isolated/fifth_baseline.sh" ready "$c3"; rc=$?
check "ready exits 1 when fifth_stale_files.txt is missing" "1" "$rc"
if ! grep -qF "is_stale: fifth_stale_files.txt missing" "$summary"; then
    printf 'FAIL: summary missing missing-file stale line (got: %s)\n' "$(cat "$summary")" >&2; failures=$((failures + 1))
fi
out=$(env -u GITHUB_STEP_SUMMARY HEAD_SHA="$c3" bash "$WORK/isolated/fifth_baseline.sh" next 2>"$WORK/err.txt"); rc=$?
check "next prints 0 when fifth_stale_files.txt is missing" "0" "$out"
if ! grep -qF "is_stale: fifth_stale_files.txt missing" "$WORK/err.txt"; then
    printf 'FAIL: stderr missing missing-file stale line (got: %s)\n' "$(cat "$WORK/err.txt")" >&2; failures=$((failures + 1))
fi

if [ "$failures" -eq 0 ]; then
    printf 'all tests passed\n'
    exit 0
fi
printf '%s test(s) failed\n' "$failures" >&2
exit 1

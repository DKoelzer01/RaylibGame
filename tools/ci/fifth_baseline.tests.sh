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
    # GET: gh api "repos/$repo/commits/<sha>/statuses?per_page=100" --jq ...
    url="${2:-}"
    path="${url#*commits/}"
    sha="${path%%/*}"
    if [ -f "$FAKE_GH_DIR/$sha.statuses" ]; then
        cat "$FAKE_GH_DIR/$sha.statuses"
        exit 0
    fi
    exit 0
fi
exit 1
EOF
    chmod +x "$FAKE_BIN/gh"
}

setup_repo() {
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
seed_status "$c1" "self-hosted/passed" "success"

# next prints 2 when fifths 0,1 are green on c3 and 2..4 missing.
seed_status "$c3" "self-hosted/fifth-0" "success"
seed_status "$c3" "self-hosted/fifth-1" "success"
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 2 with 0,1 green on c3" "2" "$out"
check "next exits 0 with 0,1 green on c3" "0" "$rc"

# A red on c3 after green on c2 makes next print that k and ready exit 1.
seed_status "$c2" "self-hosted/fifth-2" "success"
seed_status "$c3" "self-hosted/fifth-2" "failure"
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 2 after red on c3 over green on c2" "2" "$out"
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

# No baseline anywhere: five greens on the head still count for nothing.
WORK=$(mktemp -d); FAKE_GH_DIR="$WORK/fake"; FAKE_BIN="$WORK/bin"; mkdir -p "$FAKE_BIN"
make_fake_gh; export PATH="$FAKE_BIN:$PATH"; setup_repo
for k in 0 1 2 3 4; do seed_status "$c3" "self-hosted/fifth-$k" "success"; done
out=$(HEAD_SHA="$c3" bash "$SCRIPT" next); rc=$?
check "next prints 0 with no baseline despite five greens" "0" "$out"
bash "$SCRIPT" ready "$c3"; rc=$?
check "ready exits 1 with no baseline despite five greens" "1" "$rc"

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

if [ "$failures" -eq 0 ]; then
    printf 'all tests passed\n'
    exit 0
fi
printf '%s test(s) failed\n' "$failures" >&2
exit 1

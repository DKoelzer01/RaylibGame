#!/bin/bash
# (#6215) Tests for tools/ci/push_base.sh: picks the head sha of the newest earlier push run whose
#   "Static checks" job succeeded, skipping the current run, and unshallows before the ancestor test
#   so a successful run two commits back is found in a --depth=2 clone.
#   bash tools/ci/push_base.tests.sh      exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
export GIT_AUTHOR_NAME=test GIT_AUTHOR_EMAIL=test@test GIT_COMMITTER_NAME=test GIT_COMMITTER_EMAIL=test@test

# Seed: A -> B -> C -> HEAD on main, plus divergent commit D off A.
git init -q -b main "$tmp/seed"
cd "$tmp/seed" || exit 1
echo A > f; git add f; git commit -qm A; A=$(git rev-parse HEAD)
echo B > f; git add f; git commit -qm B; B=$(git rev-parse HEAD)
echo C > f; git add f; git commit -qm C; C=$(git rev-parse HEAD)
echo HEAD > f; git add f; git commit -qm HEAD; HEAD_SHA=$(git rev-parse HEAD)
git checkout -q -b divergent "$A"; echo D > f; git add f; git commit -qm D; D=$(git rev-parse HEAD)
git checkout -q main
git clone -q --bare "$tmp/seed" "$tmp/remote.git"
# Depth 2: only HEAD and C present; B is 2 behind HEAD, so a full clone cannot catch the defect.
git clone -q --depth=2 "file://$tmp/remote.git" "$tmp/work"

# Stub gh: serves canned JSON from $GH_STUB_DIR/$GH_STUB_SCENARIO, jobs by run id.
mkdir -p "$tmp/bin"
cat > "$tmp/bin/gh" <<'STUB'
#!/bin/bash
[ "${GH_STUB_FAIL:-0}" = "1" ] && { echo "stub gh failure" >&2; exit 1; }
url=${2:-}
case "$url" in
  */workflows/pr-checks.yml/runs*) cat "$GH_STUB_DIR/$GH_STUB_SCENARIO/runs.json" ;;
  */actions/runs/*/jobs*) id=$(printf '%s' "$url" | sed -E 's#.*/runs/([0-9]+)/jobs.*#\1#'); cat "$GH_STUB_DIR/$GH_STUB_SCENARIO/jobs/$id.json" ;;
  *) echo "unexpected gh api url: $url" >&2; exit 1 ;;
esac
STUB
chmod +x "$tmp/bin/gh"

# Helper: jobs/<id>.json with Static checks conclusion $2 for run $1 in scenario dir $3
mkjob() { mkdir -p "$3/jobs"; printf '{"jobs":[{"name":"Static checks","conclusion":"%s"}]}' "$2" > "$3/jobs/$1.json"; }
mkrun() { printf '{"workflow_runs":[%s]}' "$1"; } # joined run objects

# main: 999=current(success,HEAD,skipped) 998=failure@C 997=success@B 996=success@divergent
mkdir -p "$tmp/stub/main"
printf '{"id":999,"head_sha":"%s"},{"id":998,"head_sha":"%s"},{"id":997,"head_sha":"%s"},{"id":996,"head_sha":"%s"}' \
    "$HEAD_SHA" "$C" "$B" "$D" > "$tmp/list"
mkrun "$(cat "$tmp/list")" > "$tmp/stub/main/runs.json"
mkjob 999 success "$tmp/stub/main"; mkjob 998 failure "$tmp/stub/main"
mkjob 997 success "$tmp/stub/main"; mkjob 996 success "$tmp/stub/main"
# no-success: only failure runs
mkdir -p "$tmp/stub/no-success"
mkrun "{\"id\":999,\"head_sha\":\"$HEAD_SHA\"},{\"id\":998,\"head_sha\":\"$C\"}" > "$tmp/stub/no-success/runs.json"
mkjob 999 failure "$tmp/stub/no-success"; mkjob 998 failure "$tmp/stub/no-success"
# nonancestor: only success is the divergent sha
mkdir -p "$tmp/stub/nonancestor"
mkrun "{\"id\":998,\"head_sha\":\"$D\"},{\"id\":997,\"head_sha\":\"$C\"}" > "$tmp/stub/nonancestor/runs.json"
mkjob 998 success "$tmp/stub/nonancestor"; mkjob 997 failure "$tmp/stub/nonancestor"

run_case() { # name scenario want fail
    local name=$1 scenario=$2 want=$3 stubfail=${4:-0} got rc
    got=$(cd "$tmp/work" && GH_STUB_DIR="$tmp/stub" GH_STUB_SCENARIO="$scenario" GH_STUB_FAIL="$stubfail" \
        PATH="$tmp/bin:$PATH" REPO=test/repo BRANCH=main RUN_ID=999 GH_TOKEN=dummy \
        bash "$root/tools/ci/push_base.sh" 2>"$tmp/err"); rc=$?
    if [ "$rc" -eq 0 ] && [ "$got" = "$want" ]; then echo "ok   $name"; else
        echo "FAIL $name: rc=$rc got '$got', wanted '$want' (stderr: $(cat "$tmp/err"))"; fail=1; fi
}

# Re-clone before main so the depth-2 state is pristine for the unshallow check.
rm -rf "$tmp/work"; git clone -q --depth=2 "file://$tmp/remote.git" "$tmp/work"
run_case "main picks B (unshallow needed)" main "$B"
run_case "no-success -> empty" no-success ""
run_case "nonancestor -> empty" nonancestor ""
run_case "gh failure -> empty" main "" 1
# The workflow must fetch full depth on push and depth 2 otherwise: 0 is falsy, so the old
# `== 'push' && 0 || 2` always gave 2. This fails without the fetch-depth fix.
if grep -qF "fetch-depth: \${{ github.event_name != 'push' && 2 || 0 }}" "$root/.github/workflows/pr-checks.yml" \
   && ! grep -qF "github.event_name == 'push' && 0" "$root/.github/workflows/pr-checks.yml"; then
    echo "ok   workflow fetch-depth is 0 on push, 2 otherwise"
else
    echo "FAIL workflow fetch-depth expression"; fail=1
fi
exit $fail

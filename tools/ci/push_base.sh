#!/bin/bash
# (#6215) On push runs the static job diffs from the head sha of the newest earlier push run of pr-checks.yml
#   on the same branch whose "Static checks" job succeeded, not github.event.before (which may be a zero
#   sha or a sha with no history in a shallow checkout). Never fails the job: on any lookup failure, no
#   candidate, or a non-ancestor candidate it prints nothing and exits 0.
#   Env: REPO, BRANCH, RUN_ID (current run), GH_TOKEN. Caller sets `actions: read` for `gh api`.
set -uo pipefail

# List earlier push runs (newest first), skipping the current run; a gh failure is not fatal.
runs_json=$(gh api "repos/$REPO/actions/workflows/pr-checks.yml/runs?branch=$BRANCH&event=push&per_page=30" 2>/tmp/push_base_gh_err) || {
    echo "push_base: gh api workflow runs failed: $(cat /tmp/push_base_gh_err 2>/dev/null)" >&2
    exit 0
}
# Parse in API order (newest first) as "id head_sha" lines.
candidates=$(printf '%s' "$runs_json" | python3 -I -c '
import json, sys
try:
    data = json.load(sys.stdin)
except Exception as exc:
    print(f"push_base: bad workflow runs JSON: {exc}", file=sys.stderr)
    sys.exit(1)
for run in data.get("workflow_runs", []):
    if "id" in run and "head_sha" in run:
        print(run["id"], run["head_sha"])
' 2>/tmp/push_base_parse_err) || {
    echo "push_base: $(cat /tmp/push_base_parse_err 2>/dev/null)" >&2
    exit 0
}
[ -n "$candidates" ] || { echo "push_base: no workflow runs found" >&2; exit 0; }

unshallow_done=0
while read -r id sha; do
    [ -n "$id" ] || continue
    [ "$id" = "$RUN_ID" ] && continue
    jobs_json=$(gh api "repos/$REPO/actions/runs/$id/jobs?per_page=30" 2>/tmp/push_base_gh_err) || {
        echo "push_base: gh api jobs for run $id failed: $(cat /tmp/push_base_gh_err 2>/dev/null)" >&2
        continue
    }
    static_ok=$(printf '%s' "$jobs_json" | python3 -I -c '
import json, sys
try:
    data = json.load(sys.stdin)
except Exception:
    sys.exit(1)
ok = any(job.get("name") == "Static checks" and job.get("conclusion") == "success"
         for job in data.get("jobs", []))
print("1" if ok else "0")
' 2>/dev/null) || { echo "push_base: bad jobs JSON for run $id" >&2; continue; }
    [ "$static_ok" = "1" ] || continue
    # Ensure enough history BEFORE the ancestor test, once: a depth-2 checkout only has HEAD and its
    # parent, so a successful run two commits back would look like a non-ancestor without this.
    if [ "$(git rev-parse --is-shallow-repository 2>/dev/null || echo false)" = "true" ]; then
        if [ "$unshallow_done" -eq 0 ]; then
            unshallow_done=1
            if ! git fetch -q --no-tags --unshallow origin; then
                # Fall back to fetching just the candidate sha; if even that fails, try the next candidate.
                git fetch -q --no-tags --depth=1 origin "$sha" || continue
            fi
        elif ! git fetch -q --no-tags --depth=1 origin "$sha"; then
            continue
        fi
    fi
    if ! git merge-base --is-ancestor "$sha" HEAD 2>/dev/null; then
        echo "push_base: candidate $sha (run $id) is not an ancestor of HEAD" >&2
        continue
    fi
    printf '%s\n' "$sha"
    exit 0
done <<EOF
$candidates
EOF
echo "push_base: no suitable earlier push run" >&2
exit 0

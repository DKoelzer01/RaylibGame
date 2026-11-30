#!/bin/bash
# busybox (w64devkit on PATH) is not bash: re-run under Git's bash (#1477)
if [ -z "${BASH_VERSINFO:-}" ]; then for b in "C:/Program Files/Git/bin/bash.exe" "/c/Program Files/Git/bin/bash.exe" "/usr/bin/bash"; do [ -x "$b" ] && exec "$b" "$0" "$@"; done; echo "needs bash" >&2; exit 2; fi
# Runs (or finds) the self-hosted workflow for a branch, waits for it with a deadline, and lists its failures,
# each marked "known (#N)" from tools/ci/known_failures.txt or "NEW" (#1482), using the run's head SHA's list plus staging's.
#   runner_check.sh <branch> [--dispatch [--force-new]] [--regression]     or     runner_check.sh --run <run id>
R=repos/DKoelzer01/RaylibGame
root=$(git rev-parse --show-toplevel)
# (#1946) the run's head SHA's list plus staging's, so entries added there since the branch was cut count too
if [ "$1" = "--run" ]; then id=$2
else
  br=$1; shift
  if [ "$1" = "--dispatch" ] || [ "$2" = "--dispatch" ]; then
    extra=(); [[ " $* " == *" --regression "* ]] && extra=(-f regression=headless)
    # (#2468) One run per commit: a run of this branch's head that is queued, going, or finished in the last 3 hours is
    # taken, not dispatched again (the runner is serial: a second run only queues behind the first). --force-new dispatches anyway.
    headsha=$(gh api "$R/branches/$br" --jq .commit.sha 2>/dev/null)
    if [ -n "$headsha" ] && [[ " $* " != *" --force-new "* ]]; then
      cutoff=$(date -u -d '3 hours ago' +%Y-%m-%dT%H:%M:%SZ 2>/dev/null)
      id=$(gh api "$R/actions/workflows/selfhosted.yml/runs?head_sha=$headsha&event=workflow_dispatch&per_page=5" \
           --jq "[.workflow_runs[] | select(.status != \"completed\" or .created_at >= \"$cutoff\")][0].id // empty")
      [ -n "$id" ] && echo "runner-check: run $id already covers $br at ${headsha:0:8}: waiting for it instead of dispatching again (--force-new to override)"
    fi
    if [ -z "${id:-}" ]; then
    since=$(date -u +%Y-%m-%dT%H:%M:%SZ)
    gh workflow run selfhosted.yml -r "$br" "${extra[@]}" >/dev/null || exit 1
    # Wait (up to 2 min) for the run this dispatch created: the branch's previous run is listed until it registers.
    t=0
    until id=$(gh api "$R/actions/workflows/selfhosted.yml/runs?branch=$br&event=workflow_dispatch&per_page=1" \
               --jq ".workflow_runs[] | select(.created_at >= \"$since\") | .id") && [ -n "$id" ]; do
      t=$((t+1)); [ $t -gt 24 ] && { echo "runner-check: the dispatched run didn't appear within 2 min"; exit 1; }
      sleep 5
    done
    fi
  else
    id=$(gh api "$R/actions/workflows/selfhosted.yml/runs?branch=$br&per_page=1" --jq '.workflow_runs[0].id')
  fi
  [ -n "$id" ] || { echo "runner-check: no self-hosted run for $br (use --dispatch)"; exit 1; }
fi
sha=$(gh api "$R/actions/runs/$id" --jq .head_sha 2>/dev/null)
knownText=$(KNOWN_FAILURES_REF="$sha" bash "$root/tools/ci/known_list.sh")
echo "run $id: https://github.com/DKoelzer01/RaylibGame/actions/runs/$id"
echo "runner-check: THIS PROCESS IS THE WAITER (up to 60 min). It must run as a background command (run_in_background): its exit wakes the session. If you started it in the foreground, you are blocked: stop it, re-run with --run $id in the background, and take your next queue item meanwhile (#2468)."
end=$((SECONDS+3600))
until [ "$(gh api $R/actions/runs/$id --jq .status)" = completed ] || [ $SECONDS -gt $end ]; do sleep 60; done
if [ "$(gh api $R/actions/runs/$id --jq .status)" != completed ]; then
  echo "runner-check: run $id still in progress after 60 min; check again with --run $id"; exit 4
fi
concl=$(gh api $R/actions/runs/$id --jq .conclusion)
echo "conclusion: $concl"
gh api "$R/actions/runs/$id/jobs" --jq '.jobs[] | "  job \(.name): \(.conclusion)"'
[ "$concl" = success ] && exit 0
new=0
while IFS= read -r line; do
  tag="NEW"
  while IFS='|' read -r pat issue note; do
    pat=$(echo "$pat" | sed 's/[[:space:]]*$//'); [[ -z "$pat" || "$pat" == \#* ]] && continue
    if echo "$line" | grep -Eq "$pat"; then tag="known $(echo $issue)"; break; fi
  done <<< "$knownText"
  [ "$tag" = NEW ] && new=$((new+1))
  echo "  [$tag] $line"
done < <(gh run view "$id" --log 2>/dev/null | grep -E -- '-> FAIL' | grep -v '^.*=== ' | sed 's/.*Z //' | cut -c1-220 | sort -u)
echo "new failures: $new"
[ $new -eq 0 ] && exit 3 || exit 1   # 3 = red, but only known failures

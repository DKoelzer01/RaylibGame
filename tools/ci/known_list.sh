#!/bin/bash
# (#1946) The known-failures list to match a run's failures against: this checkout's tools/ci/known_failures.txt plus the
# integration branch's (origin/$INTEGRATION, default staging) and the run's head SHA's list. A branch cut before an entry
# was added would otherwise tag that failure NEW, and a PR's own new entry still counts. Prints the merged lines (CR
# stripped, duplicates dropped). The fetch failing (no network, no remote) is silent: then only the checkout's list.
# KNOWN_FAILURES_LOCAL_ONLY=1 skips the remote fetch. KNOWN_FAILURES_REF is an optional commit sha for the head list.
#   tools/ci/known_list.sh [known_failures_nogl.txt]   one list file (#2469): known_failures.txt. A line ending "(nogl only)" is
#                                                         the hosted null-GL shards' (#2123) and no one else's: they ask for it by naming
#                                                         known_failures_nogl.txt; every other consumer gets the lines without the tag.
root=$(cd "$(dirname "$0")/../.." && pwd)
b="${INTEGRATION:-staging}"
scope="${1:-known_failures.txt}"   # which view: known_failures_nogl.txt = only the (nogl only) lines
list=known_failures.txt
{
  tr -d '\r' < "$root/tools/ci/$list" 2>/dev/null
  if [ "${KNOWN_FAILURES_LOCAL_ONLY:-0}" != 1 ]; then
    # A shallow clone (the runner's checkout) fetches one commit; a full clone must not become shallow.
    depth=(); [ "$(git -C "$root" rev-parse --is-shallow-repository 2>/dev/null)" = true ] && depth=(--depth=1)
    git -C "$root" fetch --quiet "${depth[@]}" origin "$b" > /dev/null 2>&1
    git -C "$root" show "origin/$b:tools/ci/$list" 2>/dev/null | tr -d '\r'
  fi
  if [ -n "${KNOWN_FAILURES_REF:-}" ] && [ "${KNOWN_FAILURES_LOCAL_ONLY:-0}" != 1 ]; then
    git -C "$root" fetch --quiet "${depth[@]}" origin "$KNOWN_FAILURES_REF" > /dev/null 2>&1
    if [ -n "$(git -C "$root" show "$KNOWN_FAILURES_REF:tools/ci/$list" 2>/dev/null)" ]; then
      git -C "$root" show "$KNOWN_FAILURES_REF:tools/ci/$list" 2>/dev/null | tr -d '\r'
    else
      echo "known_list: could not read $list at ${KNOWN_FAILURES_REF:0:8}; the checkout's and staging's lists only" >&2
    fi
  fi
  # (#2328) The quarantined scenarios (nightly_scenarios.txt) count as known on the runner: the full tier still runs them.
  if [ "$scope" = known_failures.txt ]; then bash "$root/tools/ci/quarantine_list.sh"; fi
} | awk -v scope="$scope" '
    { tagged = ($0 ~ /\(nogl only\)[[:space:]]*$/) }
    scope == "known_failures_nogl.txt" { if (!tagged && $0 !~ /^[[:space:]]*(#|$)/) next } 
    scope != "known_failures_nogl.txt" { if (tagged) next }
    !seen[$0]++'


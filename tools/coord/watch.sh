#!/bin/bash
# (#2469, replaces the coordinator's idle-check cron) Speaks only on a CHANGE; silent otherwise. Run it every few minutes
# from a scheduled task outside any Claude session; whatever it prints is the message.
#   tools/coord/watch.sh [STATEFILE=build/coord-watch.state]      exit 0; no output = nothing changed
# Watches: (1) every open PR labelled `ready`: its checks turned green or red, or it was merged/closed; (2) sessions
# (cycle_session.sh status): over 250K tokens of context, or idle/blocked for 20+ minutes; (3) free space on C: under 10 GB;
# (4) a "PR checks" run with jobs stuck in the queue (stuck_runs.sh), once per run.
# Not here: the board inbox (an MCP store; a session reads it with board_inbox).
# Needs gh and bash; no jq or python. The state file is "key value" lines; a key that did not change prints nothing.
root=$(cd "$(dirname "$0")/../.." && pwd)
state=${1:-$root/build/coord-watch.state}
mkdir -p "$(dirname "$state")"; touch "$state"
new=$(mktemp); trap 'rm -f "$new"' EXIT
old() { awk -v k="$1" '$1 == k { sub(/^[^ ]+ /, ""); print; exit }' "$state"; }
note() { # key, value, message when it differs from the stored value
    echo "$1 $2" >> "$new"
    [ "$(old "$1")" != "$2" ] && echo "$3"
}

# (1) ready PRs: green / red / pending by the check rollup (the merge bot's "CI ok" is one of them)
gh pr list --state open --label ready --limit 50 --json number,title,statusCheckRollup 2>/dev/null \
  | perl -MJSON::PP -e 'local $/; my $d = eval { decode_json(<STDIN>) } or exit; for my $p (@$d) {
        my @c = @{ $p->{statusCheckRollup} || [] }; my $s = "pending";
        if (@c) { my $bad = grep { ($_->{conclusion} // $_->{state} // "") =~ /^(FAILURE|ERROR|CANCELLED|TIMED_OUT)$/ } @c;
                  my $open = grep { ($_->{status} // "COMPLETED") ne "COMPLETED" } @c;
                  $s = $bad ? "red" : $open ? "pending" : "green"; }
        (my $t = $p->{title}) =~ s/[\t\n]/ /g; print "$p->{number}\t$s\t$t\n" }' > "$new.prs"
while IFS=$'\t' read -r n st title; do
    [ -n "$n" ] || continue
    prev=$(old "pr$n")
    case "$st" in
        green) msg="PR #$n ($title) turned green" ;;
        red) msg="PR #$n ($title) turned red" ;;
        *) msg="" ;;
    esac
    echo "pr$n $st" >> "$new"
    [ "$prev" != "$st" ] && [ -n "$msg" ] && echo "$msg"
done < "$new.prs"
# a PR that was in the state file and is not open with `ready` any more: merged, closed or unlabelled
awk '$1 ~ /^pr[0-9]+$/ { print $1 }' "$state" | while read -r k; do
    grep -q "^$k " "$new" || echo "PR #${k#pr} left the ready list (merged, closed or unlabelled)"
done
rm -f "$new.prs"

# (2) sessions: over 250K, idle/blocked 20+ minutes (the first read of a state starts the clock)
now=$(date +%s)
bash "$root/tools/coord/cycle_session.sh" status 2>/dev/null | awk -F' +' 'NR > 1 && $0 !~ /^\(/ { print }' | while read -r line; do
    name=$(awk '{ n = ""; for (i = 1; i <= NF; i++) { if ($i ~ /^[0-9a-f]{8}$/) break; n = n (n ? " " : "") $i } print n }' <<< "$line")
    ctx=$(grep -oE ' [0-9]{4,7} ' <<< "$line" | head -1 | tr -d ' ')
    st=$(grep -oE ' (busy|idle|stopped|blocked|waiting) ' <<< "$line" | head -1 | tr -d ' ')
    key=$(tr -c 'A-Za-z0-9' '_' <<< "$name")
    if [ -n "$ctx" ] && [ "$ctx" -ge 250000 ]; then note "ctx_$key" over "Session $name is over 250K tokens ($ctx): restart it at its next task boundary"; else echo "ctx_$key ok" >> "$new"; fi
    if [ "$st" = idle ] || [ "$st" = blocked ] || [ "$st" = waiting ]; then
        since=$(old "since_$key"); [ -n "$since" ] || since=$now
        echo "since_$key $since" >> "$new"
        if [ $((now - since)) -ge 1200 ]; then note "stuck_$key $st" "$st" "Session $name has been $st for $(( (now - since) / 60 )) min"; fi
    fi
done

# (3) disk
free=$(df -Pk /c 2>/dev/null | awk 'NR == 2 { printf "%d", $4 / 1048576 }')
if [ -n "$free" ] && [ "$free" -lt 10 ]; then note disk low "C: has $free GB free"; else echo "disk ok" >> "$new"; fi

# (4) stuck runs; when gh fails, keep what was already reported
if stuck=$(bash "$root/tools/coord/stuck_runs.sh" 2>/dev/null); then
    while read -r line; do
        [ -n "$line" ] && note "stuck_run$(awk '{ print $4 }' <<< "$line")" yes "$line"
    done <<< "$stuck"
else
    grep '^stuck_run' "$state" >> "$new"
fi

sort -u "$new" > "$state"
exit 0

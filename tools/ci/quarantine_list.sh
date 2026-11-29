#!/bin/bash
# (#2328) The quarantined scenarios, as known-failure lines. A quarantined scenario is a flaky one (pass rate under 90%) that
# the batch and affected tiers skip and the full tier (the nightly) still runs: its line sits in tools/ci/nightly_scenarios.txt
# with a note instead of a timing:
#   <scenario>   # [<owner>, until <YYYY-MM-DD>] #<issue> <why>
# This prints each as a line known_list.sh consumers match (an extended regex, '|', issue, note), so a quarantined failure in
# the nightly is "known" and not red:
#   scenario: NAME -> [FTE][A-Z]+ | #N | [owner, until DATE] quarantined: why
# tools/ci/quarantine_list.sh [--names]   --names prints only the scenario names (the null-GL shards leave them out).
root=$(cd "$(dirname "$0")/../.." && pwd)
mode="${1:-}"
tr -d '\r' < "$root/tools/ci/nightly_scenarios.txt" | awk -v mode="$mode" '
    /^[[:space:]]*#/ { next }
    {
        i = index($0, "#"); if (i == 0) next
        name = substr($0, 1, i - 1); gsub(/[[:space:]]/, "", name)
        note = substr($0, i + 1); sub(/^[[:space:]]+/, "", note)
        if (name == "" || note !~ /^\[[^],]+, until [0-9-]+\] #[0-9]+/) next   # a timing line, not a quarantine
        if (mode == "--names") { print name; next }
        tag = note; sub(/\].*/, "]", tag)
        rest = note; sub(/^\[[^]]*\] */, "", rest)
        issue = rest; sub(/ .*/, "", issue); sub(/^[^ ]+ */, "", rest)
        gsub(/[.]/, "\\.", name)
        printf "scenario: %s -> [FTE][A-Z]+ | %s | %s quarantined: %s\n", name, issue, tag, rest
    }'

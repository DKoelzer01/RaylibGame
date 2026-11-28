#!/bin/bash
# (#2223) Static check 9 (#2127): every scenario (SCENARIO("...") in tests/scenarios) has an owner in
# tools/ci/scenario_owners.txt, so a flake is routed to a session.
#
#   tools/ci/scenario_owners.sh [BASE]   run from the repo root; BASE = the commit to compare against
#
# A bad owners-file line is an ::error. Exit 1 on any error.
set -uo pipefail
export LC_ALL=C
BASE="${1:-}"
SO=tools/ci/scenario_owners.txt
[ -f "$SO" ] || { echo "scenario_owners: no $SO"; exit 0; }

grep -rhoE 'SCENARIO\("[^"]+"\)' tests/scenarios 2> /dev/null | sed 's/SCENARIO("\(.*\)")/\1/' | sort -u |
    awk -v so="$SO" '
    FNR == NR { # the owners file: the regex before the last " | ", the owner after it
        sub(/\r$/, ""); if ($0 ~ /^[[:space:]]*(#|$)/) next
        i = 0; for (p = 1; p <= length($0) - 2; p++) if (substr($0, p, 3) == " | ") i = p
        if (!i) { printf "::error file=%s,line=%d::no \" | <owner>\" on the line (#2127)\n", so, FNR; bad++; next }
        re = substr($0, 1, i - 1); sub(/[[:space:]]+$/, "", re); o = substr($0, i + 3); sub(/[[:space:]].*/, "", o)
        if (o !~ /^(L&G|Water|UI\/UX|Progression|Space|Tools|Coordinator)$/) {
            printf "::error file=%s,line=%d::owner \"%s\" is not one of L&G, Water, UI/UX, Progression, Space, Tools, Coordinator (#2127)\n", so, FNR, o; bad++ }
        res[++nre] = re; next
    }
    { n++; hit = 0; for (k = 1; k <= nre; k++) if ($0 ~ res[k]) { hit = 1; break }
      if (!hit) { printf "::error file=%s::scenario %s has no owner: add a line to %s (#2127)\n", so, $0, so; bad++ } }
    END { printf "owners: %d scenarios, %d problems\n", n, bad; exit bad > 0 }' "$SO" -

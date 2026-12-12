#!/bin/bash
# (#3715) Planted-failure check, slice 1: each fault must turn its guarded scenario's verdict to FAIL when
# RAYLIBGAME_PLANT names it, and the scenario must PASS without it (a scenario that passes with its fault
# planted guards nothing, #3435). The faults (one branch each in the code) and the guard each must break:
#   combat-damage-half       Combat_DamageFor halves every hit -> combat/armour-damage ("blunt 8 lands whole")
#   deposits-no-miner-reach  Deposits_Drill hides the miner row -> factory/drill-deposit ("deposits.txt has the miner's reach")
#   animals-skip-lost-miner  Animals_Spawn drops lost_miner -> creatures/miner-turn ("a lost miner")
#
#   tools/ci/planted_failures.sh GAME [OUTDIR]   GAME: the game binary ($GAME when no argument); OUTDIR default build/planted-failures
# The verdict is each run's log line "scenario: NAME -> PASS|FAIL" (a single-name run's exit code does not carry
# the verdict, #2137); a missing verdict counts as wrong. Exit 0 only when all 6 runs match.
set -uo pipefail
game="${1:-${GAME:-}}"
[ -n "$game" ] || { echo "planted: usage: planted_failures.sh GAME [OUTDIR]" >&2; exit 2; }
out="${2:-build/planted-failures}"; mkdir -p "$out"
bad=0
for pair in "combat-damage-half combat/armour-damage" \
            "deposits-no-miner-reach factory/drill-deposit" \
            "animals-skip-lost-miner creatures/miner-turn"; do
    fault="${pair%% *}"; scen="${pair#* }"
    for mode in planted clean; do
        dir="$out/$scen/$mode"; log="$dir/run.log"; mkdir -p "$dir"
        if [ "$mode" = planted ]; then
            RAYLIBGAME_PLANT="$fault" "$game" --scenario "$scen" --scenario-no-record --scenario-out "$dir" > "$log" 2>&1
        else
            "$game" --scenario "$scen" --scenario-no-record --scenario-out "$dir" > "$log" 2>&1
        fi
        rc=$?
        want=PASS; [ "$mode" = planted ] && want=FAIL
        v="$(sed -nE "s#^scenario: .* -> (PASS|FAIL|TIMEOUT|ERROR).*#\1#p" "$log" | tail -1)"
        # A planted run that crashed right after a failed check (factory/drill-deposit steps on its null plot) has no verdict line: count it as FAIL, marked.
        if [ -z "$v" ] && [ "$mode" = planted ] && [ "$rc" -ge 128 ] && grep -q "^scenario: check .* FAIL" "$log"; then v=FAIL; echo "planted: $scen: crashed (exit $rc) after a failed check, counted as FAIL"; fi
        if [ "$v" = "$want" ]; then echo "planted: $scen $mode: $v (ok)"
        else echo "planted: $scen $mode: verdict '${v:-none}', want $want"; bad=$((bad + 1)); fi
    done
done
[ "$bad" = 0 ] || { echo "planted: $bad of 6 runs wrong" >&2; exit 1; }
echo "planted: all 3 faults break their scenario; all 3 scenarios pass clean"

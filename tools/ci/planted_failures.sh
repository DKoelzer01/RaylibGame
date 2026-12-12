#!/bin/bash
# (#3715) Planted-failure check, slices 1-2: each fault must turn its guarded scenario's verdict to FAIL when
# RAYLIBGAME_PLANT names it, and the scenario must PASS without it (a scenario that passes with its fault
# planted guards nothing, #3435). The faults (one branch each in the code) and the guard each must break:
#   combat-damage-half       Combat_DamageFor halves every hit -> combat/armour-damage ("blunt 8 lands whole")
#   deposits-no-miner-reach  Deposits_Drill hides the miner row -> factory/drill-deposit ("deposits.txt has the miner's reach")
#   animals-skip-lost-miner  Animals_Spawn drops lost_miner -> creatures/miner-turn ("a lost miner")
#   fluid-lava-no-crust       CrustLava never crusts -> fluid/lava-water ("some lava cooled to rock")
#   factory-pump-no-lift      the pump's intake takes nothing -> factory/rotary-pump ("one water unit (L)")
#   saves-load-drops-machine-state  LoadSaved drops machine contents -> saves/roundtrip ("the same after a load")
#
#   tools/ci/planted_failures.sh GAME [OUTDIR]   GAME: the game binary ($GAME when no argument); OUTDIR default build/planted-failures
# The verdict is each run's log line "scenario: NAME -> PASS|FAIL" (read from the log, not the exit code;
# a single-name run exits non-zero on FAIL too); a missing verdict counts as wrong. Exit 0 only when all 12 runs match.
set -uo pipefail
game="${1:-${GAME:-}}"
[ -n "$game" ] || { echo "planted: usage: planted_failures.sh GAME [OUTDIR]" >&2; exit 2; }
out="${2:-build/planted-failures}"; mkdir -p "$out"
bad=0
for pair in "combat-damage-half combat/armour-damage" \
            "deposits-no-miner-reach factory/drill-deposit" \
            "animals-skip-lost-miner creatures/miner-turn" \
            "fluid-lava-no-crust fluid/lava-water" \
            "factory-pump-no-lift factory/rotary-pump" \
            "saves-load-drops-machine-state saves/roundtrip"; do
    fault="${pair%% *}"; scen="${pair#* }"
    for mode in planted clean; do
        dir="$out/$scen/$mode"; log="$dir/run.log"; mkdir -p "$dir"
        if [ "$mode" = planted ]; then
            RAYLIBGAME_PLANT="$fault" "$game" --scenario "$scen" --scenario-no-record --scenario-out "$dir" > "$log" 2>&1
        else
            "$game" --scenario "$scen" --scenario-no-record --scenario-out "$dir" > "$log" 2>&1
        fi
        want=PASS; [ "$mode" = planted ] && want=FAIL
        v="$(sed -nE "s#^scenario: .* -> (PASS|FAIL|TIMEOUT|ERROR).*#\1#p" "$log" | tail -1)"
        if [ "$v" = "$want" ]; then echo "planted: $scen $mode: $v (ok)"
        else echo "planted: $scen $mode: verdict '${v:-none}', want $want"; bad=$((bad + 1)); fi
    done
done
[ "$bad" = 0 ] || { echo "planted: $bad of 12 runs wrong" >&2; exit 1; }
echo "planted: all 6 faults break their scenario; all 6 scenarios pass clean"

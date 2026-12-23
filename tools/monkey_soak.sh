#!/usr/bin/env bash
# Monkey bot soak (#4182): runs scenario playtest/monkey once per seed and reports the runs that crashed, ran past their
# time cap (a hang, or a very slow machine) or failed a check. Run from the repo root (the game reads resources/ and assets/ from there).
#
#   EXE=path/to/game tools/monkey_soak.sh OUT_DIR [SEED...]
#
# No seeds: three from the UTC date, so each night plays differently.
#   MONKEY_TURNS  actions per seed (default 60)
#   SEED_TIMEOUT  wall seconds per seed; past it the run is a timeout finding (default 300)
# Writes OUT_DIR/report.md and, per seed, OUT_DIR/monkey-<seed>/ (run.log, report/, and finding.md for a bad run).
# Exit: 0 no findings, 1 findings, 2 usage.
set -u
[ $# -ge 1 ] && [ -x "${EXE:-}" ] || { echo "usage: EXE=path/to/game $0 OUT_DIR [SEED...]" >&2; exit 2; }
mkdir -p "$1" && out=$(cd "$1" && pwd) || exit 2
shift
day=$(date -u +%Y%m%d)
[ $# -gt 0 ] || set -- "${day}0" "${day}1" "${day}2"
turns=${MONKEY_TURNS:-60}
limit=${SEED_TIMEOUT:-300}
findings=0
printf '# Monkey soak (#4182)\n\nturns per seed: %s\n\n' "$turns" > "$out/report.md"
for seed in "$@"; do
    dir="$out/monkey-$seed"
    rm -rf "$dir"
    mkdir -p "$dir"
    start=$SECONDS
    RAYLIBGAME_MONKEY_SEED="$seed" RAYLIBGAME_MONKEY_TURNS="$turns" RAYLIBGAME_PLAYTEST_OUT="$dir/report" \
        timeout -k 10 "$limit" "$EXE" --scenario playtest/monkey --scenario-no-record --scenario-out "$dir/scenario" \
        > "$dir/run.log" 2>&1
    rc=$?
    if [ "$rc" = 0 ]; then
        echo "- seed $seed: pass" >> "$out/report.md"
        echo "monkey-soak: seed $seed pass"
        continue
    fi
    # 137 is also any other SIGKILL (out of memory): a timeout only once the cap has passed
    if [ "$rc" = 124 ] || { [ "$rc" = 137 ] && [ $((SECONDS - start)) -ge "$limit" ]; }; then kind=timeout
    elif grep -q '^scenario: playtest/monkey -> ' "$dir/run.log"; then kind=fail
    else kind=crash
    fi
    findings=$((findings + 1))
    last=$(grep '^monkey: T' "$dir/run.log" | tail -1)
    {
        echo "# $kind, seed $seed (exit $rc)"
        echo
        echo "Replay: RAYLIBGAME_MONKEY_SEED=$seed RAYLIBGAME_MONKEY_TURNS=$turns \$GAME --scenario playtest/monkey"
        echo
        echo "## Last actions"
        grep '^monkey: T' "$dir/run.log" | tail -20
        echo
        echo "## Log tail"
        tail -40 "$dir/run.log"
    } > "$dir/finding.md"
    echo "- seed $seed: **$kind** (exit $rc), ${last:-no action ran}" >> "$out/report.md"
    echo "monkey-soak: FINDING $kind seed $seed exit $rc; ${last:-no action ran}"
done
echo "monkey-soak: $findings finding(s) in $# seed(s); report $out/report.md"
[ "$findings" = 0 ]

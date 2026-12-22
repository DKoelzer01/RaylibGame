#!/bin/bash
# (#5178 step 1) Compares the scenario verdicts of two self-hosted runs, one per GPU, as a markdown table on stdout.
#   tools/ci/gpu_compare.sh <intel-results-dir> <amd-results-dir>
# Each dir is searched for results.json files. Cells: pass, FAIL (also TIMEOUT, ERROR, RUNNING), SKIP, missing. Several
# results for one scenario in a dir show the worst: FAIL, then pass, then SKIP. Differing and failing rows come first;
# `cause` is left empty. Exit 0 when the table was printed; 2 for wrong arguments or a dir with no results.
set -u
export LC_ALL=C

[ $# -eq 2 ] || { echo "usage: gpu_compare.sh <intel-results-dir> <amd-results-dir>" >&2; exit 2; }

# "scenario<TAB>VERDICT" per result under dir $1. The game writes one key per line: no jq (as save_summary.sh).
verdicts() {
    local f
    while IFS= read -r f; do
        if grep -q '^  "runs": \[' "$f"; then
            # A list run's combined file repeats the per-scenario ones, except for a process that died without writing
            # results.json: the runner adds that as one line with ERROR or TIMEOUT (scenario.cpp, RunMany).
            grep -o '"scenario": "[^"]*", "verdict": "[A-Z]*"' "$f" | sed 's/"scenario": "\([^"]*\)", "verdict": "\([A-Z]*\)"/\1\t\2/'
        else
            printf '%s\t%s\n' "$(grep -m1 '"scenario"' "$f" | tr -d '\r' | sed 's/.*"scenario": *"\([^"]*\)".*/\1/')" \
                "$(grep -m1 '"verdict"' "$f" | tr -d '\r' | sed 's/.*"verdict": *"\([^"]*\)".*/\1/')"
        fi
    done < <(find "$1" -name results.json -type f)
}

declare -A intel=() amd=() all=()
rank() { case "$1" in FAIL) echo 3 ;; pass) echo 2 ;; SKIP) echo 1 ;; *) echo 0 ;; esac; }
load() { # <array name> <dir>
    local -n into=$1
    local name verdict cell found=0
    [ -d "$2" ] || { echo "gpu_compare: not a directory: $2" >&2; exit 2; }
    while IFS=$'\t' read -r name verdict; do
        [ -n "$name" ] || continue
        case "$verdict" in PASS) cell=pass ;; SKIP) cell=SKIP ;; *) cell=FAIL ;; esac
        [ "$(rank "$cell")" -gt "$(rank "${into[$name]:-}")" ] && into[$name]=$cell
        all[$name]=1
        found=1
    done < <(verdicts "$2")
    [ $found -eq 1 ] || { echo "gpu_compare: no scenario results under $2" >&2; exit 2; }
}
load intel "$1"
load amd "$2"

echo "| scenario | Intel | AMD | cause |"
echo "|---|---|---|---|"
for name in "${!all[@]}"; do
    i=${intel[$name]:-missing}; a=${amd[$name]:-missing}
    group=1
    { [ "$i" != "$a" ] || [ "$i" = FAIL ]; } && group=0
    printf '%s\t| %s | %s | %s | |\n' "$group" "$name" "$i" "$a"
done | sort | cut -f2-

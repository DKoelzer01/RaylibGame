#!/bin/bash
# (#1690) Judge the budget scenes against tools/ci/perf_budgets.txt.
#
#   tools/ci/perf_budgets.sh OUT_DIR...     one scenario-out dir per run (3 runs: the median of each metric is judged)
#
# Reads every results.json under the dirs (the scene from its "scenario" field; needs jq), prints a markdown table (scene,
# metric, value, limit, margin) to $GITHUB_STEP_SUMMARY and stdout, and decides per row:
#   limit 0          "not judged"  (a placeholder: reported only; so is a metric the scene did not report)
#   value <= limit   "ok"
#   up to 20% over   "flag"        (a warning, exit 0)
#   more than 20%    "over"        (exit 1), unless PERF_BUDGETS_ENFORCE is not 1 (the report-only week): then "would block", exit 0
#
# Rerun before failing (not done here): the workflow can rerun only the scene that is "over"
# (`game --scenario perf/<name> --scenario-no-record --scenario-out DIR4`) and pass DIR4 as one more dir; the median is then
# taken over all the dirs given.
# Env: PERF_BUDGETS_FILE (a limits file: overrides the vendor's), PERF_BUDGETS_NOTE (a line printed above the table).
# (#3568) Limits per GPU vendor, the vendor taken from, in order:
#   1. the GL renderer in every results.json ("stamp": {"gpu": ...}, src/space/scenario.cpp: GL_Caps().renderer of the
#      very process that measured; all runs must agree);
#   2. the first "GPU: <vendor> / <renderer>" (src/engine/glcaps.cpp) or "HEADLESS: EGL ..." line in PERF_BUDGETS_GPU_LOG
#      (space-separated logs or dirs);
#   3. PERF_BUDGETS_VENDOR (nvidia, intel, amd; e.g. the runner's environment), which also is the check on 1 and 2.
# nvidia: perf_budgets.txt; another vendor: perf_budgets_<vendor>.txt. Not known (or runs that disagree): nothing is
# judged, never the NVIDIA limits; a limits file with no entries (or none at all) judges nothing either. Then every
# metric the scenes reported is listed as "not judged".
set -u
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
sum="${GITHUB_STEP_SUMMARY:-/dev/null}"
enforce="${PERF_BUDGETS_ENFORCE:-0}"
[ $# -ge 1 ] || { echo "usage: perf_budgets.sh OUT_DIR..." >&2; exit 2; }
dirs=("$@")
command -v jq > /dev/null || { echo "Perf budgets: jq missing, not judged" | tee -a "$sum"; exit 0; }

vendor_of() { # a GL vendor or renderer string -> nvidia, intel, amd, software, or nothing
    case "${1,,}" in
        *nvidia*|*geforce*|*quadro*) echo nvidia ;;
        *llvmpipe*|*softpipe*|*swiftshader*|*"software rasterizer"*) echo software ;;
        *intel*) echo intel ;;
        *amd*|*radeon*) echo amd ;;
    esac
}
vendor=""; how=""
mapfile -t gpus < <(for d in "${dirs[@]}"; do find "$d" -name results.json 2> /dev/null; done | while IFS= read -r f; do
    jq -r '.stamp.gpu // empty | select(. != "")' "$f" 2> /dev/null
done | sort -u)
if [ ${#gpus[@]} -gt 1 ]; then
    how="the runs name ${#gpus[@]} different GPUs ($(printf '%s\n' "${gpus[@]}" | paste -sd ';' - | sed 's/;/; /g'))"
elif [ ${#gpus[@]} -eq 1 ]; then
    vendor="$(vendor_of "${gpus[0]}")"; how="results.json: ${gpus[0]}"
fi
if [ -z "$vendor" ] && [ ${#gpus[@]} -le 1 ] && [ -n "${PERF_BUDGETS_GPU_LOG:-}" ]; then
    read -r -a logs <<< "$PERF_BUDGETS_GPU_LOG"
    gpu="$(grep -rhE "GPU: .+ / |HEADLESS: EGL" "${logs[@]}" 2> /dev/null | head -1)"
    [ -n "$gpu" ] && { vendor="$(vendor_of "$gpu")"; how="log: ${gpu##*GPU: }"; }
fi
env_vendor="${PERF_BUDGETS_VENDOR:-}"; env_vendor="${env_vendor,,}"
if [ -n "$vendor" ] && [ -n "$env_vendor" ] && [ "$vendor" != "$env_vendor" ]; then
    echo "::warning::perf budgets: PERF_BUDGETS_VENDOR=$env_vendor, but the run's GPU is $vendor ($how): using $vendor"
elif [ -z "$vendor" ] && [ ${#gpus[@]} -le 1 ] && [ -n "$env_vendor" ]; then
    vendor="$env_vendor"; how="PERF_BUDGETS_VENDOR"
fi
if [ -n "${PERF_BUDGETS_FILE:-}" ]; then file="$PERF_BUDGETS_FILE"
elif [ "$vendor" = nvidia ]; then file="$here/perf_budgets.txt"
elif [ -n "$vendor" ]; then file="$here/perf_budgets_$vendor.txt"
else
    file=""
    echo "::warning::perf budgets: GPU vendor not known${how:+ ($how)}: nothing is judged (set PERF_BUDGETS_VENDOR on the runner)"
fi

median() { sort -g | awk '{ v[NR] = $1 } END { if (NR) print (NR % 2) ? v[(NR + 1) / 2] : (v[NR / 2] + v[NR / 2 + 1]) / 2 }'; }

out="| scene | metric | value (median) | limit (ms) | margin | verdict |\n|---|---|---|---|---|---|\n"
flags=0; overs=0; rows=0
while IFS= read -r line; do
    line="${line%%#*}"
    read -r -a w <<< "$line"
    n=${#w[@]}
    [ "$n" -ge 3 ] || continue
    rows=$((rows + 1))
    scene="${w[0]}"; limit="${w[$((n - 1))]}"; metric="${w[*]:1:$((n - 2))}"
    val="$(for d in "${dirs[@]}"; do find "$d" -name results.json 2> /dev/null; done | while IFS= read -r f; do
        jq -r --arg s "$scene" --arg m "$metric" 'select(.scenario == $s) | .metrics[]? | select(.name == $m) | .value' "$f" 2> /dev/null
    done | median)"
    if [ -z "$val" ]; then out+="| $scene | $metric | - | $limit | - | not judged (no value) |\n"; continue; fi
    verdict="$(awk -v v="$val" -v l="$limit" 'BEGIN { if (l + 0 <= 0) print "nj"; else if (v <= l) print "ok"; else if (v <= l * 1.2) print "flag"; else print "over" }')"
    margin="$(awk -v v="$val" -v l="$limit" 'BEGIN { if (l + 0 <= 0) print "-"; else printf "%+.0f%%", (v / l - 1) * 100 }')"
    case "$verdict" in
        nj)   text="not judged" ;;
        ok)   text="ok" ;;
        flag) text="flag (up to 20% over)"; flags=$((flags + 1)); echo "::warning::perf budget: $scene $metric = $val ms, $margin over $limit ms" ;;
        over) overs=$((overs + 1))
              if [ "$enforce" = 1 ]; then text="**over (blocks)**"; else text="over (would block)"; fi
              echo "::warning::perf budget: $scene $metric = $val ms, $margin over $limit ms (more than 20%)" ;;
    esac
    out+="| $scene | $metric | $(printf '%.2f' "$val") | $limit | $margin | $text |\n"
done < <([ -n "$file" ] && cat "$file" 2> /dev/null)

# No entries for this GPU (vendor not known, or an uncalibrated vendor file): report every measured metric, judge none.
if [ "$rows" -eq 0 ]; then
    while IFS=$'\t' read -r scene metric; do
        val="$(for d in "${dirs[@]}"; do find "$d" -name results.json 2> /dev/null; done | while IFS= read -r f; do
            jq -r --arg s "$scene" --arg m "$metric" 'select(.scenario == $s) | .metrics[]? | select(.name == $m) | .value' "$f" 2> /dev/null
        done | median)"
        [ -n "$val" ] && out+="| $scene | $metric | $(printf '%.2f' "$val") | - | - | not judged ($([ -n "$file" ] && echo "no budget" || echo "GPU not known")) |\n"
    done < <(for d in "${dirs[@]}"; do find "$d" -name results.json 2> /dev/null; done | while IFS= read -r f; do
        jq -r '.scenario as $s | .metrics[]? | [$s, .name] | @tsv' "$f" 2> /dev/null
    done | sort -u)
fi

{
    echo ""
    echo "### Perf budgets (#1690): ${#dirs[@]} run dir(s), medians; $([ "$enforce" = 1 ] && echo enforcing || echo report-only)"
    [ -n "${PERF_BUDGETS_NOTE:-}" ] && echo "$PERF_BUDGETS_NOTE"
    if [ -n "$file" ]; then echo "Limits: tools/ci/$(basename "$file") ($rows entries); GPU vendor: ${vendor:-not known}${how:+ ($how)}"
    else echo "**GPU vendor not known${how:+ ($how)}: nothing judged, the NVIDIA limits are not assumed. Set PERF_BUDGETS_VENDOR on the runner or PERF_BUDGETS_FILE.**"; fi
    printf '%b' "$out"
    echo ""
    echo "$overs over, $flags flagged. A limit of 0 is a placeholder (not judged yet)."
} | tee -a "$sum"
[ "$enforce" = 1 ] && [ "$overs" -gt 0 ] && exit 1
exit 0

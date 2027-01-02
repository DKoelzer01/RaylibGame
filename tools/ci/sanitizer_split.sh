#!/bin/bash
# Split sanitizer tests into halves/parts by cost (LPT, #3589): listed tests
# heaviest first, each to the lightest half, then the lightest part in that
# half; unlisted tests (cost 3 s) take their half from a hash of the name,
# then the lightest part in that half.
# Unlisted tests cost 3 s (see sanitizer_costs.txt); plan limit 3300 s (55 min).
set -uo pipefail

usage() { echo "usage: $0 --half-for-date YYYY-MM-DD | --list FILE --costs FILE --parts N [--half H --part P | --plan]" >&2; exit 2; }

if [ "${1:-}" = "--half-for-date" ]; then
    [ $# -eq 2 ] || usage
    d="$2"
    [[ "$d" =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]] || exit 2
    epoch=$(date -d "$d" +%s 2>/dev/null) || exit 2
    [ "$(date -d "@$epoch" +%F 2>/dev/null)" = "$d" ] || exit 2
    days=$(( epoch / 86400 ))
    if [ $(( days % 2 )) -eq 0 ]; then echo 0; else echo 1; fi
    exit 0
fi

list=""; costs=""; parts=""; half=""; part=""; plan=0
while [ $# -gt 0 ]; do
    case "$1" in
        --list) [ $# -ge 2 ] || usage; list="$2"; shift 2 ;;
        --costs) [ $# -ge 2 ] || usage; costs="$2"; shift 2 ;;
        --parts) [ $# -ge 2 ] || usage; parts="$2"; shift 2 ;;
        --half) [ $# -ge 2 ] || usage; half="$2"; shift 2 ;;
        --part) [ $# -ge 2 ] || usage; part="$2"; shift 2 ;;
        --plan) plan=1; shift ;;
        *) usage ;;
    esac
done
[ -n "$list" ] && [ -n "$costs" ] && [ -n "$parts" ] || usage
[[ "$parts" =~ ^[0-9]+$ ]] || usage
parts=$((10#$parts))
[ "$parts" -ge 1 ] || usage
[ -f "$list" ] && [ -f "$costs" ] || usage
if [ "$plan" -eq 1 ]; then
    [ -z "$half" ] && [ -z "$part" ] || usage
else
    [ -n "$half" ] && [ -n "$part" ] || usage
    [[ "$half" =~ ^[01]$ ]] || usage
    [[ "$part" =~ ^[0-9]+$ ]] || usage
    part=$((10#$part))
    [ "$part" -lt "$parts" ] || usage
fi

awk -v parts="$parts" -v half="$half" -v part="$part" -v plan="$plan" '
    function hash_half(s,   h, k, pos, alpha) {
        alpha = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_./-"
        h = 5381
        for (k = 1; k <= length(s); k++) { pos = index(alpha, substr(s, k, 1)); if (pos == 0) pos = 1; h = (h * 33 + pos) % 1000000007 }
        return h % 2
    }
    FNR == NR {
        if ($0 ~ /^[[:space:]]*(#|$)/) next
        nf = split($0, f, "|")
        if (nf < 2) next
        name = f[1]; gsub(/^[[:space:]]+|[[:space:]]+$/, "", name)
        sec = f[2]; gsub(/^[[:space:]]+|[[:space:]]+$/, "", sec)
        if (name != "" && sec ~ /^[0-9]+$/) cost[name] = sec + 0
        next
    }
    { gsub(/\r$/, ""); if ($0 == "") next; names[++n] = $0 }
    END {
        # Listed tests first, heaviest first (as before); unlisted keep list order.
        for (i = 1; i <= n; i++) {
            if (names[i] in cost) { ln[++nl] = names[i]; lc[nl] = cost[names[i]] }
            else un[++nu] = names[i]
        }
        for (i = 2; i <= nl; i++) {
            k = i; while (k > 1 && lc[k] > lc[k-1]) { t = lc[k]; lc[k] = lc[k-1]; lc[k-1] = t; t = ln[k]; ln[k] = ln[k-1]; ln[k-1] = t; k-- }
        }
        for (h = 0; h < 2; h++) for (p = 0; p < parts; p++) load[h SUBSEP p] = 0
        for (h = 0; h < 2; h++) hload[h] = 0
        for (i = 1; i <= nl; i++) {
            bh = 0; if (hload[1] < hload[0]) bh = 1
            bp = 0; for (p = 1; p < parts; p++) if (load[bh SUBSEP p] < load[bh SUBSEP bp]) bp = p
            for (j = 1; j <= n; j++) if (names[j] == ln[i]) { ah[j] = bh; ap[j] = bp }
            load[bh SUBSEP bp] += lc[i]; hload[bh] += lc[i]
            cnt[bh SUBSEP bp]++
        }
        for (i = 1; i <= nu; i++) {
            bh = hash_half(un[i])
            bp = 0; for (p = 1; p < parts; p++) if (load[bh SUBSEP p] < load[bh SUBSEP bp]) bp = p
            for (j = 1; j <= n; j++) if (names[j] == un[i]) { ah[j] = bh; ap[j] = bp }
            load[bh SUBSEP bp] += 3; hload[bh] += 3
            cnt[bh SUBSEP bp]++
        }
        if (plan) {
            over = 0
            for (h = 0; h < 2; h++) for (p = 0; p < parts; p++) {
                printf "half %d part %d: planned %ds, %d test(s)\n", h, p, load[h SUBSEP p], cnt[h SUBSEP p] + 0
                if (load[h SUBSEP p] > 3300) over = 1
            }
            exit over
        } else {
            out = ""
            for (i = 1; i <= n; i++) if (ah[i] == half && ap[i] == part) out = (out == "" ? names[i] : out ":" names[i])
            print out
        }
    }
' "$costs" "$list"

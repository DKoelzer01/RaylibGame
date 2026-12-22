#!/bin/bash
# (#2435, perf review #2412 A1) The PC perf check: the budget scenes N times (default 3) on a quiet machine with an -O3 build,
# the medians against tools/ci/perf_baseline_pc.txt, a table, one history file per run. Exit 1 when a metric is over its
# threshold. For the playtest-build check and the nightly; the runner's perf budgets (#1690) stay report-only.
#   tools/perf_check.sh [--exe build/x/bin/game.exe] [--rounds 3] [--baseline FILE] [--update-baseline] [--allow-o1]
#                       [--history DIR] [--out DIR]
# Baseline lines: `scene | metric | value | kind`; kind mean (+8% fails), p95 (+15%), phase (+20%). A metric named
# `phase:NAME` is a start phase's ms from results.json "load.phases" (first-frame, bake, river-network, ...).
# Needs: the quiet slot (tools/slot.sh request <min> quiet <what>), perl (JSON::PP: no jq on this PC), an -O3 build (stamp timing_valid; --allow-o1 only to
# try the script). Not here yet (#2435): --play-new, --play-load and --test-flow runs, the nightly task.
root=$(cd "$(dirname "$0")/.." && pwd)
exe="$root/build/check/bin/game.exe"; rounds=3; baseline="$root/tools/ci/perf_baseline_pc.txt"; update=0; o1=0
hist="${PERF_HISTORY:-Z:/claude-media/raylib-test-history}"; out=""
while [ $# -gt 0 ]; do case "$1" in
    --exe) exe="$2"; shift 2 ;; --rounds) rounds="$2"; shift 2 ;; --baseline) baseline="$2"; shift 2 ;;
    --update-baseline) update=1; shift ;; --allow-o1) o1=1; shift ;; --history) hist="$2"; shift 2 ;; --out) out="$2"; shift 2 ;;
    *) echo "perf_check: unknown argument $1" >&2; exit 2 ;;
esac; done
[ -x "$exe" ] || { echo "perf_check: no exe at $exe" >&2; exit 2; }
[ -f "$baseline" ] || { echo "perf_check: no baseline at $baseline" >&2; exit 2; }
if (cd "$root" && bash tools/slot.sh quiet-other) > /dev/null 2>&1; then
    echo "perf_check: someone else holds a quiet window; take the slot (tools/slot.sh request <min> quiet perf-check) first" >&2; exit 2
fi
out="${out:-$root/build/perf-check-$(date +%Y%m%d-%H%M%S)}"; mkdir -p "$out"
median() { sort -g | awk '{ a[NR] = $1 } END { if (NR) print (NR % 2) ? a[(NR + 1) / 2] : (a[NR / 2] + a[NR / 2 + 1]) / 2 }'; }

scenes=$(grep -v '^\s*#' "$baseline" | awk -F'|' 'NF >= 4 { gsub(/^ +| +$/, "", $1); print $1 }' | sort -u)
for s in $scenes; do
    for r in $(seq 1 "$rounds"); do
        echo "perf_check: $s round $r/$rounds"
        # (#2433) the result stamp's "quiet_slot": asked before every run, a hold can expire between two
        quiet=0; (cd "$root" && bash tools/slot.sh quiet-mine) > /dev/null 2>&1 && quiet=1
        RAYLIBGAME_QUIET_SLOT="${RAYLIBGAME_QUIET_SLOT:-$quiet}" timeout 600 "$exe" --scenario "$s" --scenario-no-record --scenario-out "$out/$r" > "$out/$(echo "$s" | tr / _)-$r.log" 2>&1 || echo "perf_check: $s round $r exited non-zero"
    done
done

# -O3 and a quiet machine, from the stamps the runs wrote (#2433)
stamps=$(find "$out" -name results.json | while IFS= read -r f; do perl -MJSON::PP -0777 -ne '$s = decode_json($_)->{stamp} // {}; print "$s->{opt} " . ($s->{timing_valid} ? "true" : "false") . "\n"' "$f"; done | sort -u)
valid=1; echo "$stamps" | grep -q false && valid=0
[ "$valid" = 0 ] && [ "$o1" = 0 ] && { echo "perf_check: the build's timings are not valid ($stamps): build with -DRAYLIBGAME_FAST_BUILD=OFF, or --allow-o1 to only try the script" >&2; exit 2; }

fails=0; rows=""; newbase=""
while IFS='|' read -r s m v k; do
    s=$(echo "$s" | xargs); [[ -z "$s" || "$s" == \#* ]] && continue
    m=$(echo "$m" | xargs); v=$(echo "$v" | xargs); k=$(echo "$k" | xargs)
    case "$k" in mean) lim=8 ;; p95) lim=15 ;; phase) lim=20 ;; *) echo "perf_check: unknown kind '$k' in $baseline" >&2; exit 2 ;; esac
    cur=$(find "$out" -name results.json | while IFS= read -r f; do perl -MJSON::PP -0777 -ne 'BEGIN { ($s, $m) = splice(@ARGV, 1, 2) } my $d = decode_json($_); exit unless ($d->{scenario} // "") eq $s; if ($m =~ /^phase:(.*)/) { print $_->{ms}, "\n" for grep { $_->{name} eq $1 } @{ $d->{load}{phases} // [] } } else { print $_->{value}, "\n" for grep { $_->{name} eq $m } @{ $d->{metrics} // [] } }' "$f" "$s" "$m";     done | median)
    if [ -z "$cur" ]; then rows+="| $s | $m | $v | - | - | NO VALUE |\n"; fails=$((fails + 1)); newbase+="$s | $m | $v | $k\n"; continue; fi
    pct=$(awk -v c="$cur" -v b="$v" 'BEGIN { if (b + 0 <= 0) print 0; else printf "%.1f", (c / b - 1) * 100 }')
    over=$(awk -v p="$pct" -v l="$lim" 'BEGIN { print (p > l) ? 1 : 0 }')
    [ "$over" = 1 ] && { fails=$((fails + 1)); verdict="OVER (+${lim}%)"; } || verdict=ok
    rows+="| $s | $m | $v | $(printf '%.2f' "$cur") | ${pct}% | $verdict |\n"
    newbase+="$s | $m | $(printf '%.2f' "$cur") | $k\n"
done < "$baseline"

sha=$(git -C "$root" rev-parse --short HEAD 2> /dev/null)
report=$({
    echo "perf_check $(date -Iseconds) commit $sha, $rounds rounds, stamps: $(echo "$stamps" | tr '\n' ';')"
    [ "$valid" = 0 ] && echo "TIMINGS NOT VALID (-O1 or not quiet): for trying the script only"
    echo "| scene | metric | baseline | median | change | verdict |"
    printf '%b' "$rows"
    echo "$fails over or missing."
})
echo "$report"
mkdir -p "$hist" 2> /dev/null && echo "$report" > "$hist/$(date +%Y%m%d-%H%M%S)-${sha}-perf.txt" && echo "perf_check: history file written to $hist"
if [ "$update" = 1 ]; then
    { grep '^\s*#' "$baseline"; printf '%b' "$newbase"; } > "$baseline.new" && mv "$baseline.new" "$baseline" && echo "perf_check: baseline updated"
    exit 0
fi
[ "$fails" -eq 0 ]

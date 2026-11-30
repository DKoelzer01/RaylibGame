#!/bin/bash
# (#2335) Static check 11: no unexplained wall-clock reads in scenarios (tests/scenarios/*.cpp, *.h).
#
#   tools/ci/wall_clock_check.sh [BASE]   run from the repo root; BASE = the commit to compare against
#
# A scenario's steps run on sim time; the headless sim runs up to 40x wall time and a loaded machine slower than it, so a
# wait or a deadline on the wall clock passes on one machine and fails on another (8+ times in two days, process audit
# #2327 finding 4). The harness pauses step deadlines while the world works, and a step waiting on other wall-clock work
# says c.waitingForWall (scenario.h). Every other wall read - std::chrono ...::now(), GetTime(), clock(), time(),
# GetFrameTime(), c.wall - needs "wall-clock: <why>" in a comment on its line or the line above (a timing metric, real-time
# pacing of a socket client, the audio device).
#
# An unmarked read is an ::error on a line this branch adds (its text is not in BASE's copy of the file), else a ::warning
# (so an older branch, e.g. ladder, isn't broken by its existing scenarios). Without BASE every hit is a warning.
# Prints "wall_clock: <n> unmarked (<e> errors)" last. Exit 1 on any error.
set -uo pipefail
export LC_ALL=C
BASE="${1:-}"
if [ -n "$BASE" ] && ! git cat-file -e "$BASE^{commit}" 2>/dev/null; then
    echo "wall_clock: base $BASE is not a commit here: hits are warnings"; BASE=""
fi

errors=0; hits=0
tmp="$(mktemp)"; trap 'rm -f "$tmp"' EXIT
# (#2669) One grep picks the files that can hold a read (a superset of the awk pattern below): the per-file git show + awk
# below took 5+ minutes over all ~230 files on Windows (process starts), and only the few files with a read need them.
mapfile -t cands < <(grep -lE '::now\(\)|GetTime\(\)|GetFrameTime\(\)|clock\(\)|time\((nullptr|NULL|0)\)|c\.wall' tests/scenarios/*.cpp tests/scenarios/*.h 2> /dev/null)
for f in "${cands[@]:-}"; do
    [ -f "$f" ] || continue
    : > "$tmp"
    [ -n "$BASE" ] && git show "$BASE:$f" 2> /dev/null | tr -d '\r' > "$tmp"
    out="$(tr -d '\r' < "$f" | awk -v f="$f" -v basef="$tmp" -v hasbase="$([ -n "$BASE" ] && echo 1 || echo 0)" '
        BEGIN { while ((getline l < basef) > 0) inbase[l] = 1; close(basef)
                pat = "::now\\(\\)|(^|[^A-Za-z0-9_])(GetTime|GetFrameTime|clock)\\(\\)|(^|[^A-Za-z0-9_])time\\((nullptr|NULL|0)\\)|(^|[^A-Za-z0-9_])c\\.wall([^A-Za-z0-9_]|$)" }
        {
            code = $0; sub(/\/\/.*/, "", code)
            if (code ~ pat && $0 !~ /wall-clock:/ && prev !~ /wall-clock:/) {
                lvl = (hasbase && !($0 in inbase)) ? "error" : "warning"
                printf "::%s file=%s,line=%d::a wall-clock read in a scenario (#2335): wait with c.waitingForWall, or say why with a \"wall-clock: <why>\" comment on the line (a metric, real-time pacing)\n", lvl, f, NR
            }
            prev = $0
        }')"
    [ -n "$out" ] || continue
    printf '%s\n' "$out"
    hits=$((hits + $(printf '%s\n' "$out" | wc -l)))
    errors=$((errors + $(printf '%s\n' "$out" | grep -c '^::error' || true)))
done
echo "wall_clock: $hits unmarked ($errors errors)"
[ "$errors" -eq 0 ]

#!/bin/bash
# (#6141) carol's clock-snap verdict for tools/test_join.sh, split so a FAIL says why.
# Sourced by test_join.sh; tested by tools/join_verdict.tests.sh. No game code here.
#   carol_verdict <log> <exit code> <timeout seconds>   prints the verdict line, then (on FAIL) a reason
#     line and the log's time line; returns 0 = PASS, 1 = FAIL. The PASS condition is unchanged:
#     hook line present, a bench: join line present, no big correction.
#   print_join_timeline <name> <log>   first and last line, the join/sync/bake/connect milestones,
#     then the last 30 lines. The game's printf lines carry no timestamps (src/space/main.cpp prints
#     bare "join: ..."/"bench: join ..." lines), so this shows order only.

print_join_timeline() { # name log
    local name="$1" log="$2"
    if [ ! -f "$log" ]; then echo "test_join: time line ($name): no log file"; return; fi
    echo "test_join: time line ($name) from $log (log lines carry no timestamps: order only):"
    echo "  first: $(head -1 "$log")"
    echo "  last:  $(tail -1 "$log")"
    echo "  milestones:"
    grep -E -h '^join: (joined |could not join|synced:|the player starts|test hook: world clock moved|erosion bake from the server: (done|[^ ]+ MB in)|erosion bake \([^)]*\):|cache:)|World ready in|^bench: join' "$log" | sed 's/^/    /' || true
    echo "  last 30 lines:"
    tail -30 "$log" | sed 's/^/    /'
}

carol_verdict() { # log exit-code timeout-seconds
    local log="$1" rc="$2" limit="$3"
    if [ ! -f "$log" ]; then
        echo "test_join: clock snap at join (#797): carol -> FAIL"
        echo "test_join: clock snap at join (#797): carol reason: not reached: no log file (carol exit $rc)"
        print_join_timeline carol "$log"
        return 1
    fi
    local big hook bench
    big=$(grep -m1 '^join: big correction' "$log" || true)
    hook=$(grep -m1 '^join: test hook: world clock moved' "$log" || true)
    bench=$(grep -m1 '^bench: join' "$log" || true)
    if [ -n "$big" ]; then
        echo "test_join: clock snap at join (#797): carol -> FAIL"
        echo "test_join: clock snap at join (#797): carol reason: big correction: $big"
        print_join_timeline carol "$log"
        return 1
    fi
    if [ -n "$hook" ] && [ -n "$bench" ]; then
        echo "test_join: clock snap at join (#797): carol -> PASS"
        return 0
    fi
    if [ -z "$bench" ]; then
        local why="not reached: no bench: join line (hook line $([ -n "$hook" ] && echo present || echo missing), carol exit $rc"
        if [ "$rc" = 124 ] || [ "$rc" = 137 ]; then why="$why; killed by the $limit s limit)"; else why="$why)"; fi
        echo "test_join: clock snap at join (#797): carol -> FAIL"
        echo "test_join: clock snap at join (#797): carol reason: $why"
        print_join_timeline carol "$log"
        return 1
    fi
    echo "test_join: clock snap at join (#797): carol -> FAIL"
    echo "test_join: clock snap at join (#797): carol reason: hook line missing although bench: join is there ($bench)"
    print_join_timeline carol "$log"
    return 1
}

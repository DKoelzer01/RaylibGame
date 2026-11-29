#!/bin/bash
# busybox (w64devkit on PATH) is not bash: re-run under Git's bash (#1477)
if [ -z "${BASH_VERSINFO:-}" ]; then for b in "C:/Program Files/Git/bin/bash.exe" "/c/Program Files/Git/bin/bash.exe" "/usr/bin/bash"; do [ -x "$b" ] && exec "$b" "$0" "$@"; done; echo "needs bash" >&2; exit 2; fi
# Start, check and wait for a test run without hand-written poll loops (#2290). Wraps tools/quiet.sh.
#
#   tools/testrun.sh start <label> [--sample "<ERE>" N] -- <command...>   in the background; returns at once
#   tools/testrun.sh status <label>            state, elapsed, last line, FAIL lines so far (the 15-45 s check)
#   tools/testrun.sh wait <label> [deadline_s] until it ends or the deadline (default 900 s): quiet.sh's summary, then
#                                              each scenario's verdict and failed checks from its results.json. Exit code:
#                                              the run's; 1 if a scenario did not PASS though the code was 0 (#2137);
#                                              124 at the deadline (the run goes on); 125 it died without an exit code
#   tools/testrun.sh stop <label>              end it (the whole process tree)
#   tools/testrun.sh list                      every run and its state
#   tools/testrun.sh selftest
#
# Run `wait` with the Bash tool's run_in_background: one notification when the run ends, no poll loop. The slot rules
# apply to the command as to any game run. State in build/testruns/<label>/: cmd, started, pid, run.log (the full log),
# summary (quiet.sh's output), rc (the exit code, written last), sample (the --sample pattern and N).
set -u

repo="$(cd "$(dirname "$0")/.." && pwd)"
root="$repo/build/testruns"
self="$repo/tools/testrun.sh"
quiet="$repo/tools/quiet.sh"
fail_re='-> FAIL|FAILED|scenario: .* FAIL'

usage() { sed -n '/^#   tools\/testrun.sh start/,/^#   tools\/testrun.sh selftest/p' "$self" | sed 's/^# \{0,1\}//' >&2; }

dir_of() { echo "$root/$(printf '%s' "$1" | tr -c 'A-Za-z0-9._-' '_')"; }

# running | done | died (no rc and the process is gone)
state() {
    if [ -f "$1/rc" ]; then echo done
    elif [ -f "$1/pid" ] && kill -0 "$(cat "$1/pid")" 2>/dev/null; then echo running
    else echo died; fi
}

elapsed() {
    local end
    if [ -f "$1/rc" ]; then end=$(date -r "$1/rc" +%s); else end=$(date +%s); fi
    echo $(( end - $(cat "$1/started") ))
}

need() { [ -f "$1/started" ] || { echo "testrun: no run '$2' (tools/testrun.sh list)" >&2; exit 2; }; }

# stdin -> lines cut to 200 columns, CR removed
clip() { sed 's/\r$//' | cut -c1-200; }

fail_lines() { grep -E -- "$fail_re" "$1/run.log" 2>/dev/null | grep -v -- ' 0 failed' | clip; }

sample_lines() {
    [ -f "$1/sample" ] || return 0
    local ere n
    ere=$(head -n 1 "$1/sample"); n=$(tail -n 1 "$1/sample")
    echo "  every ${n}th line matching '$ere' (the last 20):"
    grep -E -- "$ere" "$1/run.log" 2>/dev/null | awk -v n="$n" 'NR % n == 0' | tail -n 20 | clip | sed 's/^/    /'
}

# Each "scenario: results <dir>/results.json" line of the log: the verdict and the failed checks. Returns 1 when any
# scenario did not PASS.
scenario_report() {
    local bad=0 f verdict
    while IFS= read -r f; do
        f="${f%%,*}"
        [ -f "$f" ] || { echo "  scenario: $f is missing"; bad=1; continue; }
        verdict=$(grep -m1 '"verdict"' "$f" | sed 's/.*: "\(.*\)",\{0,1\}/\1/')
        echo "  scenario $(grep -m1 '"scenario"' "$f" | sed 's/.*: "\(.*\)",\{0,1\}/\1/'): $verdict $(grep -m1 '"reason"' "$f" | sed 's/.*: "\(.*\)",\{0,1\}/\1/' | clip)"
        grep '"pass": false' "$f" | sed 's/^ *//' | clip | sed 's/^/    failed check: /'
        [ "$verdict" = PASS ] || bad=1
    done < <(sed -n 's/^scenario: results \(.*\/results\.json\).*/\1/p' "$1/run.log" 2>/dev/null | sed 's/\r$//' | sort -u)
    return $bad
}

# End the run's whole process tree: taskkill on the Windows pid (git bash), else the process group.
kill_tree() {
    local pid="$1" w=""
    [ -r "/proc/$pid/winpid" ] && w=$(cat "/proc/$pid/winpid")
    if [ -n "$w" ] && command -v taskkill >/dev/null 2>&1; then MSYS2_ARG_CONV_EXCL='*' taskkill /F /T /PID "$w" >/dev/null 2>&1
    else kill -- "-$pid" 2>/dev/null || kill "$pid" 2>/dev/null; fi
}

cmd_start() {
    local label="${1:-}"; [ -n "$label" ] || { usage; exit 2; }
    shift
    local ere="" n=""
    while [ $# -gt 0 ]; do
        case "$1" in
            --sample) [ $# -ge 3 ] || { usage; exit 2; }; ere="$2"; n="$3"; shift 3 ;;
            --) shift; break ;;
            *) usage; exit 2 ;;
        esac
    done
    [ $# -gt 0 ] || { usage; exit 2; }
    local d; d=$(dir_of "$label")
    if [ -f "$d/started" ] && [ "$(state "$d")" = running ]; then
        echo "testrun: $label is already running (pid $(cat "$d/pid")): wait for it or stop it" >&2; exit 2
    fi
    rm -rf "$d"; mkdir -p "$d"
    printf '%q ' "$@" > "$d/cmd"
    date +%s > "$d/started"
    [ -n "$ere" ] && printf '%s\n%s\n' "$ere" "$n" > "$d/sample"
    # The wrapper writes rc last (tmp + rename), so a reader never sees a half-written code.
    nohup bash -c 'rc="$1"; shift; "$@"; echo $? > "$rc.tmp"; mv "$rc.tmp" "$rc"' testrun "$d/rc" \
        bash "$quiet" --label "$label" --log "$d/run.log" -- "$@" > "$d/summary" 2>&1 < /dev/null &
    echo $! > "$d/pid"
    echo "testrun: started $label (pid $!), log $d/run.log"
    echo "  next: tools/testrun.sh status $label in 15-45 s; tools/testrun.sh wait $label (run_in_background)"
}

cmd_status() {
    local d; d=$(dir_of "${1:-}"); need "$d" "${1:-}"
    local s; s=$(state "$d")
    echo "testrun: $1 $s, $(elapsed "$d") s$([ -f "$d/rc" ] && echo ", exit $(cat "$d/rc")"), log $d/run.log"
    [ -s "$d/run.log" ] && echo "  last: $(tail -n 1 "$d/run.log" | clip)"
    local fl; fl=$(fail_lines "$d")
    if [ -n "$fl" ]; then echo "  FAIL lines so far: $(echo "$fl" | wc -l)"; echo "$fl" | head -n 5 | sed 's/^/    /'; fi
    sample_lines "$d"
}

cmd_wait() {
    local d; d=$(dir_of "${1:-}"); need "$d" "${1:-}"
    local deadline="${2:-900}" t0=$SECONDS
    while [ ! -f "$d/rc" ]; do
        if [ "$(state "$d")" = died ]; then echo "testrun: $1 died without an exit code (log $d/run.log)"; tail -n 5 "$d/run.log" 2>/dev/null | clip; exit 125; fi
        if [ $((SECONDS - t0)) -ge "$deadline" ]; then
            echo "testrun: $1 still running after $deadline s (the run goes on; tools/testrun.sh status|stop $1)"; exit 124
        fi
        sleep 2
    done
    local rc; rc=$(cat "$d/rc")
    cat "$d/summary"
    sample_lines "$d"
    if ! scenario_report "$d"; then
        [ "$rc" -eq 0 ] && { echo "testrun: exit code 0 but a scenario did not PASS (#2137)"; exit 1; }
    fi
    exit "$rc"
}

cmd_stop() {
    local d; d=$(dir_of "${1:-}"); need "$d" "${1:-}"
    if [ "$(state "$d")" != running ]; then echo "testrun: $1 is not running ($(state "$d"))"; return 0; fi
    kill_tree "$(cat "$d/pid")"
    local t0=$SECONDS
    while [ "$(state "$d")" = running ] && [ $((SECONDS - t0)) -lt 10 ]; do sleep 1; done
    [ -f "$d/rc" ] || echo 137 > "$d/rc"   # a killed wrapper never writes it
    echo "testrun: $1 stopped"
}

cmd_list() {
    local d any=""
    for d in "$root"/*/; do
        [ -f "$d/started" ] || continue
        any=1
        echo "$(basename "$d") $(state "$d") $(elapsed "$d") s$([ -f "$d/rc" ] && echo " exit $(cat "$d/rc")") $(head -c 80 "$d/cmd")"
    done
    [ -n "$any" ] || echo "testrun: no runs"
}

cmd_selftest() {
    local fails=0 out rc p="selftest-$$"
    chk() { if [ "$2" = "$3" ]; then echo "  ok   $1"; else echo "  FAIL $1: got '$2', want '$3'"; fails=$((fails + 1)); fi; }
    "$self" start "$p-a" --sample 'tick' 2 -- bash -c 'for i in 1 2 3 4; do echo tick $i; done; echo "x -> FAIL"; sleep 1; exit 3' > /dev/null
    out=$("$self" wait "$p-a" 30); rc=$?
    chk "exit code of the run is kept" "$rc" 3
    chk "the FAIL line reaches the summary" "$(echo "$out" | grep -c -- '-> FAIL')" 1
    chk "--sample prints every 2nd match" "$(echo "$out" | grep -c 'tick [24]')" 2
    "$self" start "$p-b" -- bash -c 'sleep 60' > /dev/null
    chk "status of a running run" "$("$self" status "$p-b" | grep -c ' running,')" 1
    "$self" wait "$p-b" 1 > /dev/null; chk "wait deadline" "$?" 124
    "$self" stop "$p-b" > /dev/null
    chk "stop ends it" "$(state "$(dir_of "$p-b")")" done
    "$self" start "$p-c" -- bash -c 'echo ok' > /dev/null
    "$self" wait "$p-c" 30 > /dev/null; chk "a passing run exits 0" "$?" 0
    local rj="$root/$p-sc/results.json"; mkdir -p "$root/$p-sc"
    printf '{\n  "scenario": "x/y",\n  "verdict": "FAIL",\n  "reason": "a check failed",\n  "checks": [\n    {"name": "n", "pass": false, "detail": "d"}\n  ]\n}\n' > "$rj"
    "$self" start "$p-d" -- bash -c "echo 'scenario: results $rj, capture kept'" > /dev/null
    out=$("$self" wait "$p-d" 30); rc=$?
    chk "exit 0 with a failed scenario becomes 1 (#2137)" "$rc" 1
    chk "the failed check is shown" "$(echo "$out" | grep -c 'failed check')" 1
    chk "list names the runs" "$("$self" list | grep -c "^$p-")" 4
    rm -rf "$(dir_of "$p-a")" "$(dir_of "$p-b")" "$(dir_of "$p-c")" "$(dir_of "$p-d")" "$root/$p-sc"
    [ "$fails" -eq 0 ] && echo "testrun selftest: PASS" || echo "testrun selftest: FAIL ($fails)"
    exit "$fails"
}

cmd="${1:-}"; [ $# -gt 0 ] && shift
case "$cmd" in
    start) cmd_start "$@" ;;
    status) cmd_status "$@" ;;
    wait) cmd_wait "$@" ;;
    stop) cmd_stop "$@" ;;
    list) cmd_list ;;
    selftest) cmd_selftest ;;
    *) usage; exit 2 ;;
esac

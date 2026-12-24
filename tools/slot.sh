#!/bin/bash
# busybox (w64devkit on PATH) is not bash: re-run under Git's bash (#1477)
if [ -z "${BASH_VERSINFO:-}" ]; then for b in "C:/Program Files/Git/bin/bash.exe" "/c/Program Files/Git/bin/bash.exe" "/usr/bin/bash"; do [ -x "$b" ] && exec "$b" "$0" "$@"; done; echo "needs bash" >&2; exit 2; fi
# The PC's machine slot (#1477): one session runs the game, tests, benches or captures at a time.
# State lives in the main checkout, shared by every worktree: .machine-lock (who holds the machine) and
# .machine-queue (who waits). A session is named by its worktree folder (override with SLOT_NAME).
#
#   tools/slot.sh request <minutes> [quiet] <what>   queue, then wait (up to 60 min) until you hold the machine
#                                                    (run it in the background; it returns when it's yours)
#   tools/slot.sh take <minutes> [quiet] <what>      take it now if it's free (or already yours)
#   tools/slot.sh extend <minutes>                   more time on your hold
#   tools/slot.sh free                               release it; with no hold, cancel your queued requests (#2880)
#   tools/slot.sh status                             holder, quiet or not, until when, and the queue
#   tools/slot.sh wait-quiet                         block until no one else's quiet window is on (max 30 min)
#   tools/slot.sh quiet-mine                         exit 0 if THIS session holds a quiet slot (#2433)
#   tools/slot.sh holds [name]                       exit 0 if name (default: this session) holds the machine
#   tools/slot.sh holder-info                        print holder|session-id (the machine guard's lookup, #1919)
#   tools/slot.sh quiet-other                        exit 0 (and print the holder) if someone ELSE holds a quiet slot
#   tools/slot.sh queue-rm <name> | queue-top <name> coordinator: drop or move an entry to the front
# "quiet" = nobody else compiles or runs anything (timing, A/B, screenshots that need a calm machine).
# A hold expires at its end time (+2 min grace), so a crashed session can't block the machine.
# A queued request whose heartbeat (6th field) is 60 s+ stale is dropped by any slot.sh call (#4012).

common=$(git rev-parse --path-format=absolute --git-common-dir 2>/dev/null) || { echo "slot: not in a git checkout" >&2; exit 2; }
ROOT=$(dirname "$common")
LOCK="$ROOT/.machine-lock"; QUEUE="$ROOT/.machine-queue"; MUTEX="$ROOT/.machine-lock.d"
me=${SLOT_NAME:-$(basename "$(git rev-parse --show-toplevel 2>/dev/null)")}
now() { date +%s; }
hhmm() { date -d "@$1" +%H:%M 2>/dev/null || echo "$1"; }

lockon() { local t=0; until mkdir "$MUTEX" 2>/dev/null; do sleep 0.2; t=$((t+1)); [ $t -gt 150 ] && rm -rf "$MUTEX"; done; }
lockoff() { rmdir "$MUTEX" 2>/dev/null; }

# current holder fields: holder|mode|until|what|session (empty when free or expired). The session is the Claude session
# id (#1919): the machine guard matches it against the hook event's, because a session (or its subagent) can hold the
# slot under another worktree's name than the folder its hooks see. It goes last so an older slot.sh still reads the rest.
sid=${CLAUDE_CODE_SESSION_ID:-}
current() {
  [ -f "$LOCK" ] || return 1
  IFS='|' read -r h m u w s < "$LOCK"
  [ -n "$h" ] && [ "$(now)" -le $(( u + 120 )) ] || return 1
  echo "$h|$m|$u|$w|$s"
}
holder() { current | cut -d'|' -f1; }

# Queue heartbeat (#4012): a line's last field is the epoch seconds its waiter last saw it; any slot.sh call drops
# lines 60+ s stale, so a dead requester cannot hold the queue head. A 5-field line (older slot.sh) is stamped
# with now: fresh on first seen. The caller's own line is always refreshed. Caller must hold the lock.
queue_beat() {
  [ -s "$QUEUE" ] || return 0
  local t tmp
  t=$(now); tmp="$QUEUE.tmp.beat"
  awk -F'|' -v t="$t" -v me="$me" '
    $1 == me && NF >= 5 { print $1 "|" $2 "|" $3 "|" $4 "|" $5 "|" t; next }
    NF >= 6 && $NF ~ /^[0-9]+$/ && (t - $NF) > 60 { next }
    NF == 5 { print $0 "|" t; next }
    { print $0 }' "$QUEUE" > "$tmp"
  mv "$tmp" "$QUEUE"
}
sweep() { lockon; queue_beat; lockoff; }

parse() { # minutes [quiet] what...
  mins=$1; shift; mode=run
  [ "$1" = quiet ] && { mode=quiet; shift; }
  what="$*"
  [[ "$mins" =~ ^[0-9]+$ ]] || { echo "slot: minutes must be a number" >&2; exit 2; }
  # 15 min at most (the test-batch limit), except the user's playtest hold (SLOT_NAME=playtest, set by the coordinator),
  # a full regression (SLOT_NAME=regression) and the AI playtester's nightly run (SLOT_NAME=playtester, started by
  # tools/playtest.sh, up to 180 min, #3086).
  case "$me" in
    playtester) [ "$mins" -le 180 ] || { echo "slot: playtester holds are 180 minutes at most (#3086)" >&2; exit 2; } ;;
    playtest|regression) ;;
    *) [ "$mins" -le 15 ] || { echo "slot: 15 minutes at most (the test-batch limit); split longer work" >&2; exit 2; } ;;
  esac
}

write_hold() { echo "$me|$mode|$(( $(now) + mins*60 ))|${what//|//}|$sid" > "$LOCK"; }

# A warning (never a refusal: a full disk must not block the run that cleans it) when the drive holding the repo has
# under SLOT_DISK_WARN_GB free (default 20). The PC's drive filled up on 2026-11-27 with nothing warning first (#2065).
disk_check() {
  local warn=${SLOT_DISK_WARN_GB:-20} kb
  kb=$(df -Pk "$ROOT" 2>/dev/null | awk 'NR==2 {print $4}')
  [[ "$kb" =~ ^[0-9]+$ ]] || return 0
  [ $(( kb / 1048576 )) -lt "$warn" ] || return 0
  echo "slot: WARNING low disk: $(( kb / 1048576 )) GB free on $ROOT's drive (under $warn GB, #2065). Usual hogs: build/scen-trees dumps, idle worktrees under .claude/worktrees (clean and pushed ones), build/logs." >&2
}

cmd=$1; shift
case "$cmd" in status|take|request) disk_check ;; esac
case "$cmd" in
  status)
    sweep
    if c=$(current); then IFS='|' read -r h m u w s <<< "$c"; echo "held by $h ($m) until $(hhmm $u): $w${s:+ [session ${s:0:8}]}"; else echo "free"; fi
    if [ -s "$QUEUE" ]; then echo "queue:"; n=1; while IFS='|' read -r qn qm qmode qw qt; do echo "  $n. $qn $qm min $qmode: $qw"; n=$((n+1)); done < "$QUEUE"; else echo "queue: empty"; fi ;;
  take)
    parse "$@"; lockon; queue_beat
    h=$(holder)
    if [ -z "$h" ] || [ "$h" = "$me" ]; then write_hold; lockoff; echo "slot: $me holds the machine ($mode) until $(hhmm $(( $(now)+mins*60 )))"
    else lockoff; echo "slot: busy, held by $h. Use: tools/slot.sh request $mins ${mode/run/} $what" >&2; exit 1; fi ;;
  request)
    parse "$@"
    lockon; queue_beat; grep -v "^$me|" "$QUEUE" 2>/dev/null > "$QUEUE.tmp"; echo "$me|$mins|$mode|${what//|//}|$(now)|$(now)" >> "$QUEUE.tmp"; mv "$QUEUE.tmp" "$QUEUE"; lockoff
    end=$(( $(now) + 3600 )); last=""
    while :; do
      lockon; queue_beat
      h=$(holder); first=$(head -1 "$QUEUE" 2>/dev/null | cut -d'|' -f1)
      if { [ -z "$h" ] || [ "$h" = "$me" ]; } && [ "$first" = "$me" ]; then
        write_hold; tail -n +2 "$QUEUE" > "$QUEUE.tmp"; mv "$QUEUE.tmp" "$QUEUE"; lockoff
        echo "GO: $me holds the machine ($mode) until $(hhmm $(( $(now)+mins*60 ))): $what"
        echo "When done: tools/slot.sh free"; exit 0
      fi
      pos=$(grep -n "^$me|" "$QUEUE" | cut -d: -f1); lockoff
      [ -z "$pos" ] && { echo "slot: your request was removed from the queue" >&2; exit 1; }
      msg="waiting: position $pos, machine ${h:-free}"; [ "$msg" != "$last" ] && { echo "$msg"; last=$msg; }
      [ "$(now)" -gt $end ] && { lockon; grep -v "^$me|" "$QUEUE" > "$QUEUE.tmp"; mv "$QUEUE.tmp" "$QUEUE"; lockoff; echo "slot: gave up after 60 min (dropped from the queue)" >&2; exit 1; }
      sleep 10
    done ;;
  extend)
    lockon; c=$(current); IFS='|' read -r h m u w s <<< "$c"
    if [ "$h" = "$me" ]; then echo "$h|$m|$(( $(now) + $1*60 ))|$w|$s" > "$LOCK"; lockoff; echo "slot: extended to $(hhmm $(( $(now)+$1*60 )))"
    else lockoff; echo "slot: you don't hold the machine" >&2; exit 1; fi ;;
  free)
    lockon; queue_beat; h=$(holder)
    if [ "$h" = "$me" ] || [ "${1:-}" = "--force" ]; then rm -f "$LOCK"
    else # (#2880) not the holder: this cancels my waiting requests. A holder's free keeps its own next queued request
        grep -v "^$me|" "$QUEUE" 2>/dev/null > "$QUEUE.tmp"; mv "$QUEUE.tmp" "$QUEUE" 2>/dev/null
    fi
    lockoff; echo "slot: free" ;;
  holds) [ "$(holder)" = "${1:-$me}" ] ;;
  holder-info) c=$(current) || exit 1; IFS='|' read -r h m u w s <<< "$c"; echo "$h|$s" ;;
  quiet-other)
    c=$(current) || exit 1; IFS='|' read -r h m u w s <<< "$c"
    [ "$m" = quiet ] && [ "$h" != "$me" ] && { echo "$h until $(hhmm $u)"; exit 0; }; exit 1 ;;
  quiet-mine)
    c=$(current) || exit 1; IFS='|' read -r h m u w s <<< "$c"
    [ "$m" = quiet ] && [ "$h" = "$me" ] ;;
  wait-quiet)
    end=$(( $(now) + 1800 ))
    while q=$("$0" quiet-other); do [ "$(now)" -gt $end ] && { echo "slot: quiet window still on after 30 min ($q)" >&2; exit 1; }; sleep 15; done ;;
  queue-rm) lockon; queue_beat; grep -v "^$1|" "$QUEUE" > "$QUEUE.tmp"; mv "$QUEUE.tmp" "$QUEUE"; lockoff ;;
  queue-top) lockon; queue_beat; { grep "^$1|" "$QUEUE"; grep -v "^$1|" "$QUEUE"; } > "$QUEUE.tmp"; mv "$QUEUE.tmp" "$QUEUE"; lockoff ;;
  *) sed -n '2,22p' "$0"; exit 2 ;;
esac

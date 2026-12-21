#!/bin/bash
# busybox (w64devkit on PATH) is not bash: re-run under Git's bash (#1477)
if [ -z "${BASH_VERSINFO:-}" ]; then for b in "C:/Program Files/Git/bin/bash.exe" "/c/Program Files/Git/bin/bash.exe" "/usr/bin/bash"; do [ -x "$b" ] && exec "$b" "$0" "$@"; done; echo "needs bash" >&2; exit 2; fi
# (#1897) Restart a topic session with a fresh context at a task boundary (user, 2026-11-26: the coordinator may stop and
# restart topic sessions itself). Long sessions cost more per call: every call re-reads the whole context (#1874).
#
#   tools/coord/cycle_session.sh status                   every background session: context tokens, state, cwd
#   tools/coord/cycle_session.sh check <id|name>          exit 0 when it is over the threshold (180K), 1 when not
#   tools/coord/cycle_session.sh self [--handoff <file>]  a session restarts ITSELF (detached, after its turn ends; handoff <60 min old)
#   tools/coord/cycle_session.sh restart <id|name> [--dry] [--cwd <dir>] [--handoff <file>] [--model <model>]
#                                                         stop it, take it off the list, start it again (same name, cwd,
#                                                         permission mode and model) with --autocompact 300000
#     --cwd <dir>       start the new session there instead (and look for its handoff there) (#1928)
#     --handoff <file>  the handoff the new session reads; default: <cwd>/build/session-handoff-<slug>.md when it
#                       exists (slug = the name in lower case, dashes: "UI/UX and Adventure" -> ui-ux-and-adventure),
#                       else <cwd>/build/session-handoff.md. The prompt names its absolute path.
#     --model <model>   start the new session on this model (sonnet, opus, haiku or a full id) instead of the old one's (#2296)
# Two live sessions in one cwd would read each other's build/session-handoff.md: status marks them (!), restart warns.
#
# The coordinator's steps, with its own tools in between:
#   1. `check <name>`; over the threshold: SendMessage the session "finish your task, write build/session-handoff.md
#      (what's done, PRs, what's next), then stop", with notify_when_idle: true, and wait for the idle notice.
#   2. `restart <name>`. Peers keep messaging it by name; the user opens it with `claude attach "<name>"`.
# The old conversation is kept (`claude --resume` lists it).
#
# `claude rm` deletes the session's worktree when Claude created it and it has no uncommitted changes (tested
# 2026-11-26, #1897): the restarted session would lose its folder and any unpushed commits. So the old entry is removed
# only when its cwd is not under .claude/worktrees/; otherwise it stays listed (stopped) and this script says so.
#
# Thresholds (#3584): subagent 120K handoff, topic session 180K (default here), coordinator 250K (CYCLE_THRESHOLD=250000;
# also the backstop for topic sessions), --autocompact 300000 only the safety net above all of them.
# Env: CYCLE_THRESHOLD (tokens, default 180000), CYCLE_AUTOCOMPACT (default 300000).
set -u
threshold=${CYCLE_THRESHOLD:-180000}
autocompact=${CYCLE_AUTOCOMPACT:-300000}
projects="$HOME/.claude/projects"

# id <TAB> sessionId <TAB> name <TAB> status <TAB> state <TAB> cwd, one line per background session
agents() {
    claude agents --json 2>/dev/null | perl -MJSON::PP -0777 -ne '
        my $a = eval { decode_json($_) } || [];
        for my $s (@$a) { next unless ($s->{kind} // "") eq "background";
            print join("\t", map { $s->{$_} // "" } qw(id sessionId name status state cwd)), "\n"; }'
}

transcript() { ls "$projects"/*/"$1".jsonl 2>/dev/null | head -1; }

# the context of the session's last call (input + cache read + cache write), and its permission mode and model
# (the last ones the transcript names): "<tokens> <mode> <model>"
profile() {
    local t; t=$(transcript "$1")
    [ -n "$t" ] || { echo "? - -"; return; }
    tail -c 4000000 "$t" | perl -ne '
        if (/"usage":\{([^}]*)\}/) { my $u = $1; my $n = 0;
            $n += $1 while $u =~ /"(?:input_tokens|cache_read_input_tokens|cache_creation_input_tokens)":(\d+)/g; $ctx = $n; }
        $mode = $1 while /"permissionMode":"([^"]+)"/g;
        $model = $1 if /"type":"assistant"/ && /"model":"(claude-[^"]+)"/;
        END { printf "%s %s %s\n", $ctx // "?", $mode // "-", $model // "-" }'
}

find_one() { # <id or name> -> the agents line of that session (by id first; a name must be unique)
    local hits; hits=$(agents | awk -F'\t' -v n="$1" '$1 == n')
    [ -n "$hits" ] || hits=$(agents | awk -F'\t' -v n="$1" '$3 == n')
    [ -n "$hits" ] || { echo "cycle: no background session with the id or name '$1' (tools/coord/cycle_session.sh status)" >&2; return 1; }
    if [ "$(printf '%s\n' "$hits" | wc -l)" -gt 1 ]; then
        # (a stopped copy kept by an earlier restart shares the name; `state` is the task's state, not the process's)
        echo "cycle: several sessions are named '$1': give the id (first column of 'status'):" >&2
        printf '%s\n' "$hits" | cut -f1,3,4,6 >&2
        return 1
    fi
    printf '%s\n' "$hits"
}

normcwd() { local p=${1//\\//}; p=${p%/}; printf '%s' "${p,,}"; }
slug() { local s=${1,,}; s=$(printf '%s' "$s" | sed -E 's/[^a-z0-9]+/-/g; s/^-+//; s/-+$//'); printf '%s' "$s"; }

# the other live (not stopped) sessions whose cwd is <cwd>, excluding <id>: "name (id)" per line
cwd_peers() { # <cwd> <id>
    local want; want=$(normcwd "$1")
    agents | while IFS=$'\t' read -r id sid name status state cwd; do
        [ "$id" = "$2" ] && continue; [ "$status" = stopped ] && continue
        [ "$(normcwd "$cwd")" = "$want" ] && echo "$name ($id)"
    done
}

case "${1:-status}" in
status)
    all=$(agents)
    printf '%-26s %-9s %9s %-8s %-8s %s\n' name id context status state cwd
    while IFS=$'\t' read -r id sid name status state cwd; do
        [ -n "$id" ] || continue
        read -r ctx _ _ <<< "$(profile "$sid")"
        mark=""; [ "$ctx" != "?" ] && [ "$ctx" -ge "$threshold" ] && mark=" *"
        if [ "$status" != stopped ]; then
            n=$(printf '%s\n' "$all" | awk -F'\t' -v c="$(normcwd "$cwd")" -v me="$id" '
                $1 != me && $4 != "stopped" { p = $6; gsub(/\\/, "/", p); sub(/\/$/, "", p); if (tolower(p) == c) k++ } END { print k + 0 }')
            [ "$n" -gt 0 ] && mark="$mark !"
        fi
        printf '%-26s %-9s %9s %-8s %-8s %s%s\n' "$name" "$id" "$ctx" "$status" "$state" "$cwd" "$mark"
    done <<< "$all"
    echo "(* over $threshold tokens: cycle it at its next task boundary)"
    echo "(! another live session shares this cwd: give each its own handoff (build/session-handoff-<slug>.md) or restart with --cwd)" ;;
check)
    line=$(find_one "${2:?usage: check <name>}") || exit 2
    IFS=$'\t' read -r id sid name status state cwd <<< "$line"
    read -r ctx _ _ <<< "$(profile "$sid")"
    echo "$name ($id): $ctx tokens of context (threshold $threshold), $status/$state"
    [ "$ctx" != "?" ] && [ "$ctx" -ge "$threshold" ] ;;
request)
    # (#2560) Tell the session's Stop guard that a restart is pending, so it may end its turn with queue items open.
    line=$(find_one "${2:?usage: request <name>}") || exit 2
    IFS=$'\t' read -r id sid name status state cwd <<< "$line"
    fwd=${cwd//\\//}; [ -d "$fwd/build" ] || { echo "cycle: no build folder in $cwd"; exit 2; }
    echo "restart requested for $name $(date -u +%FT%TZ)" > "$fwd/build/restart-requested"
    echo "cycle: $name ($id): marker written at $fwd/build/restart-requested; the session may now stop, then: restart $name" ;;
self)
    # (#2469, user 2026-11-30) A topic session restarts ITSELF at a task boundary: write build/session-handoff*.md first, then run
    # `tools/coord/cycle_session.sh self [--handoff <file>]`, then end the turn. The restart runs detached (a process outside
    # this session's tree, or `claude stop` would kill the script that starts the replacement), waits for the session to go
    # idle (marker written, so the Stop guard lets the turn end), stops it and starts the new one. Needs this session's id
    # (CLAUDE_CODE_SESSION_ID) and a handoff written in the last 60 minutes.
    shift
    handoff=""
    while [ $# -gt 0 ]; do
        case "$1" in
            --handoff) handoff=${2:?usage: self [--handoff <file>]}; shift ;;
            *) echo "cycle: unknown option '$1' (usage: self [--handoff <file>])" >&2; exit 2 ;;
        esac
        shift
    done
    sid_me=${CLAUDE_CODE_SESSION_ID:-}
    [ -n "$sid_me" ] || { echo "cycle: CLAUDE_CODE_SESSION_ID is not set: not running inside a session" >&2; exit 2; }
    line=$(agents | awk -F'\t' -v s="$sid_me" '$2 == s' | head -1)
    [ -n "$line" ] || { echo "cycle: this session ($sid_me) is not in 'claude agents' (not a background session?): ask the coordinator" >&2; exit 2; }
    IFS=$'\t' read -r id sid name status state cwd <<< "$line"
    fwd=${cwd//\//}
    if [ -z "$handoff" ]; then
        handoff="$fwd/build/session-handoff-$(slug "$name").md"
        [ -f "$handoff" ] || handoff="$fwd/build/session-handoff.md"
    fi
    case "$handoff" in /*|[A-Za-z]:*) ;; *) handoff="$fwd/$handoff" ;; esac
    [ -f "$handoff" ] || { echo "cycle: no handoff at $handoff: write it first (done, PRs, next, blocked), then run self again" >&2; exit 2; }
    [ -n "$(find "$handoff" -mmin -60 2>/dev/null)" ] || { echo "cycle: $handoff is older than 60 min: update it first" >&2; exit 2; }
    read -r ctx _ _ <<< "$(profile "$sid")"
    me=$(cd "$(dirname "$0")" && pwd -W 2>/dev/null || pwd)/$(basename "$0")
    bashexe="C:/Program Files/Git/bin/bash.exe"; [ -x "$bashexe" ] || bashexe=bash
    log="$fwd/build/self-restart.log"
    cmdline="\"$bashexe\" -c '\"$me\" restart $id --when-idle 30 --handoff \"$handoff\" > \"$log\" 2>&1'"
    # Win32_Process.Create starts it outside this session's process tree and job object
    powershell -NoProfile -Command "\$r = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{CommandLine = '${cmdline//\'/\'\'}'}; exit ([int]\$r.ReturnValue)" > /dev/null \
        || { echo "cycle: could not start the detached restart" >&2; exit 1; }
    echo "cycle: $name ($id, $ctx tokens): restart started, log $log. End your turn now (no further tool calls): the new session reads $handoff." ;;
restart)
    usage="usage: restart <id|name> [--dry] [--cwd <dir>] [--handoff <file>] [--model <model>] [--when-idle <minutes>]"
    who=${2:?$usage}; shift 2
    dry=0; newcwd=""; handoff=""; newmodel=""; whenidle=""
    while [ $# -gt 0 ]; do
        case "$1" in
            --dry) dry=1 ;;
            --when-idle) whenidle=${2:?$usage}; shift ;;
            --cwd) newcwd=${2:?$usage}; shift ;;
            --handoff) handoff=${2:?$usage}; shift ;;
            --model) newmodel=${2:?$usage}; shift ;;
            *) echo "cycle: unknown option '$1' ($usage)" >&2; exit 2 ;;
        esac
        shift
    done
    line=$(find_one "$who") || exit 2
    IFS=$'\t' read -r id sid name status state cwd <<< "$line"
    read -r ctx mode model <<< "$(profile "$sid")"
    oldmodel=$model; [ -n "$newmodel" ] && model=$newmodel # (#2296) a restart onto another model
    if [ "$status" = busy ] && [ -n "$whenidle" ]; then
        # (#2469) --when-idle: write the restart marker (the Stop guard then lets the session end its turn), then poll until the
        # session has read idle twice in a row (a single read can be a stale notice from before its next turn started).
        fwd0=${cwd//\\//}
        [ -d "$fwd0/build" ] && echo "restart requested for $name $(date -u +%FT%TZ)" > "$fwd0/build/restart-requested"
        echo "cycle: '$name' is busy: waiting up to $whenidle min for it to go idle (marker written)"
        t0=$SECONDS; idle=0
        while [ $((SECONDS - t0)) -lt $((whenidle * 60)) ]; do
            sleep "${CYCLE_IDLE_POLL:-20}"
            line=$(find_one "$who") || exit 2
            IFS=$'\t' read -r id sid name status state cwd <<< "$line"
            if [ "$status" = busy ]; then idle=0; else idle=$((idle + 1)); [ $idle -ge 2 ] && break; fi
        done
        [ $idle -ge 2 ] || { echo "cycle: '$name' did not go idle within $whenidle min: not restarted"; exit 3; }
        read -r ctx mode model <<< "$(profile "$sid")"
        oldmodel=$model; [ -n "$newmodel" ] && model=$newmodel
    fi
    [ "$status" = busy ] && { echo "cycle: '$name' is busy: wait for its idle notice first, or use --when-idle <minutes>"; exit 3; }
    oldcwd=$cwd
    if [ -n "$newcwd" ]; then
        [ -d "$newcwd" ] || { echo "cycle: --cwd '$newcwd' is not a folder"; exit 2; }
        cwd=$(cd "$newcwd" && pwd -W 2>/dev/null || pwd)
    fi
    fwd=${cwd//\\//}
    if [ -z "$handoff" ]; then
        handoff="$fwd/build/session-handoff-$(slug "$name").md"
        [ -f "$handoff" ] || handoff="$fwd/build/session-handoff.md"
    fi
    case "$handoff" in /*|[A-Za-z]:*) ;; *) handoff="$fwd/$handoff" ;; esac
    peers=$(cwd_peers "$cwd" "$id")
    if [ -n "$peers" ]; then
        echo "cycle: warning: other live sessions in $cwd: $(printf '%s' "$peers" | paste -sd, -)"
        case "$handoff" in */build/session-handoff.md)
            echo "cycle: warning: they share build/session-handoff.md: check it is $name's (or pass --handoff / --cwd)" ;; esac
    fi
    prompt="You are the $name session, restarted with a fresh context (tools/coord/cycle_session.sh, #1897). Read CLAUDE.md and your handoff $handoff, check your board_inbox, then continue the work the handoff names."
    args=(--bg -n "$name" --autocompact "$autocompact")
    [ "$mode" != - ] && args+=(--permission-mode "$mode")
    [ "$model" != - ] && args+=(--model "$model")
    # rm deletes a Claude-made worktree: judge by the OLD session's cwd, which is what rm would act on
    canrm=1; case "${oldcwd//\\//}" in */.claude/worktrees/*) canrm=0 ;; esac
    echo "cycle: $name ($id, $ctx tokens, $status/$state, $oldmodel) in $oldcwd${newcwd:+ -> restarts in $cwd}${newmodel:+ -> on $newmodel}"
    [ -f "$handoff" ] || echo "cycle: warning: no handoff at $handoff: the new session starts from CLAUDE.md alone"
    if [ $dry = 1 ]; then
        echo "  claude stop $id"
        [ $canrm = 1 ] && echo "  claude rm $id" || echo "  (no rm: the cwd is a Claude worktree; rm could delete it)"
        echo "  (cd \"$cwd\" && claude ${args[*]} \"$prompt\")"
        exit 0
    fi
    claude stop "$id" || { echo "cycle: stop failed"; exit 1; }
    rm -f "${oldcwd//\\//}/build/restart-requested" "$fwd/build/restart-requested" # (#2560) the new session is guarded again
    if [ $canrm = 1 ]; then claude rm "$id" || echo "cycle: rm $id failed: the stopped copy stays listed as '$name'"
    else echo "cycle: kept the stopped entry $id (its cwd is a Claude worktree, which rm could delete): 'claude agents' lists '$name' twice; the new one is the running one"; fi
    (cd "$cwd" && claude "${args[@]}" "$prompt")
    # (#2467) A restart is done when the new session is WORKING, not when it started: a Progression restart sat 9 h on a
    # permission prompt with nobody told. Within CYCLE_HEALTH_WAIT seconds (default 180) its transcript must show a tool
    # call; otherwise say so (exit 4) with the status the agents list gives, for the coordinator to look at.
    wait=${CYCLE_HEALTH_WAIT:-180}; t0=$SECONDS; health=""
    while [ $((SECONDS - t0)) -lt "$wait" ]; do
        nl=$(agents | awk -F'\t' -v n="$name" -v old="$id" '$3 == n && $1 != old' | tail -1)
        if [ -n "$nl" ]; then
            IFS=$'\t' read -r nid nsid _ nstatus nstate _ <<< "$nl"
            nt=$(transcript "$nsid")
            # a tool RESULT: a call with no result is a permission prompt waiting (the 9 h Progression case)
            if [ -n "$nt" ] && grep -q '"type":"tool_result"' "$nt" 2>/dev/null; then health=ok; break; fi
        fi
        sleep 10
    done
    if [ "$health" = ok ]; then echo "cycle: health: $name ($nid) is working (a tool call within $((SECONDS - t0)) s)"; exit 0; fi
    echo "cycle: HEALTH: $name did not make a tool call within ${wait} s (${nstatus:-no new session listed}/${nstate:-?}): it may be blocked on a permission prompt: attach and look (claude attach \"$name\")" >&2
    exit 4 ;;
*)
    sed -n '4,28p' "$0"; exit 2 ;;
esac

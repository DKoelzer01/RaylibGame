#!/bin/bash
# busybox (w64devkit on PATH) is not bash: re-run under Git's bash
if [ -z "${BASH_VERSINFO:-}" ]; then for b in "C:/Program Files/Git/bin/bash.exe" "/c/Program Files/Git/bin/bash.exe" "/usr/bin/bash"; do [ -x "$b" ] && exec "$b" "$0" "$@"; done; echo "needs bash" >&2; exit 2; fi
# (#2065) The C: drive fills with what sessions leave under their build/ folders (2026-11-30: 40 GB in session build
# subfolders, 9.6 GB of it one bench run). Reports, or with --do removes/archives, in four steps:
#   1. run output   build/{cap*,sc-*,c[0-9]*,cracks*,captures,art*,scen-*,audit,xid,base*} with no file written for 2 days:
#                   archived to Z:\claude-media\agent-runs\<checkout>\ (robocopy /MOVE), then gone from C:
#   2. build variants  build/{gns,o3} unused for 7 days: deleted (a rebuild recreates them)
#   3. logs         build/logs files older than 3 days, %TEMP%\raylib-capture older than 2 days: deleted
#   4. worktrees    clean worktrees fully pushed (or merged into staging) that no session uses: `git worktree remove`
#                   (the old build/wt-prune.sh); a worktree is KEPT (printed "KEEP <path>: <reason>") when its git index or HEAD file changed in the last 48 h, or a running process's command line contains its path; playtest/release ones are protected by the prot regex (#3076)
# usage: disk_sweep.sh [--do] [--pressure]   (--pressure: act only when C: has less than 20 GB free; CLEAN_BELOW_GB overrides)
# Never touches build/check (a session's working build), the user's root checkout or ./game.exe.
set -u
do=0; pressure=0; wts=1
for a in "$@"; do case "$a" in --do) do=1 ;; --pressure) pressure=1 ;; --no-worktrees) wts=0 ;; *) echo "usage: disk_sweep.sh [--do] [--pressure] [--no-worktrees]" >&2; exit 2 ;; esac; done
free_gb=$(df -k /c | awk 'NR==2{printf "%d", $4/1048576}')
if [ $pressure = 1 ] && [ "$free_gb" -ge "${CLEAN_BELOW_GB:-20}" ]; then echo "disk_sweep: $free_gb GB free: nothing to do"; exit 0; fi
home=$(cd ~ && pwd); media=/z/claude-media/agent-runs
[ -d "$media" ] || media="Z:/claude-media/agent-runs"
act() { [ $do = 1 ] && echo "$1" || echo "WOULD $1"; }
old() { # <dir> <days>: true when no file in it was written in the last <days> days
    [ -z "$(find "$1" -type f -mtime -"$2" -print -quit 2>/dev/null)" ]
}
checkouts=$(ls -d "$home"/RaylibGame "$home"/RaylibGame-* "$home"/RaylibGame/.claude/worktrees/*/ 2>/dev/null | sed 's|/$||')
total=0
for co in $checkouts; do
    [ "$co" = "$home/RaylibGame" ] && continue
    b="$co/build"; [ -d "$b" ] || continue
    name=$(basename "$co")
    # 1. run output -> claude-media
    for d in "$b"/cap* "$b"/sc-* "$b"/c[0-9]* "$b"/cracks* "$b"/captures "$b"/art* "$b"/scen-* "$b"/audit "$b"/xid "$b"/base*; do
        [ -d "$d" ] || continue
        old "$d" 2 || continue
        mb=$(du -sm "$d" 2>/dev/null | cut -f1); total=$((total + mb))
        if [ $do = 1 ]; then
            if [ -d "$(dirname "$media")" ]; then
                dest="$media/$name/$(basename "$d")"
                MSYS_NO_PATHCONV=1 cmd /c robocopy "$(cygpath -w "$d")" "$(cygpath -w "$dest")" /E /MOVE /MT:8 /R:1 /W:1 /NFL /NDL /NJH /NJS /NP > /dev/null 2>&1
                rc=$? # robocopy: 0-7 = success, 8+ = failure
                if [ $rc -lt 8 ]; then
                    rmdir "$d" 2>/dev/null; echo "ARCHIVED $mb MB $d -> $dest"
                else echo "FAILED archive $d (kept)"; fi
            else echo "SKIP $d: claude-media share not reachable (kept)"; fi
        else echo "WOULD ARCHIVE $mb MB $d -> claude-media/agent-runs/$name/"; fi
    done
    # 2. build variants
    for d in "$b"/gns "$b"/o3; do
        [ -d "$d" ] || continue
        old "$d" 7 || continue
        mb=$(du -sm "$d" 2>/dev/null | cut -f1); total=$((total + mb))
        if [ $do = 1 ]; then rm -rf "$d"; echo "DELETED $mb MB $d"; else echo "WOULD DELETE $mb MB $d"; fi
    done
    # 3. logs
    if [ -d "$b/logs" ]; then
        n=$(find "$b/logs" -type f -mtime +3 2>/dev/null | wc -l)
        if [ "$n" -gt 0 ]; then
            if [ $do = 1 ]; then find "$b/logs" -type f -mtime +3 -delete 2>/dev/null; echo "DELETED $n old logs in $b/logs"; else echo "WOULD DELETE $n old logs in $b/logs"; fi
        fi
    fi
done
# %TEMP%\raylibgame_scenarios\<stamp>\ holds each scenario/regression run's output (2026-11-30: 134 runs, 24 GB in one day):
# a run folder with no write for 6 hours is judged by now, so it is deleted.
scn="${TEMP:-/tmp}/raylibgame_scenarios"
if [ -d "$scn" ]; then
    for d in "$scn"/*/; do
        [ -d "$d" ] || continue
        [ -z "$(find "$d" -type f -mmin -360 -print -quit 2>/dev/null)" ] || continue
        mb=$(du -sm "$d" 2>/dev/null | cut -f1); total=$((total + mb))
        if [ $do = 1 ]; then rm -rf "$d"; echo "DELETED $mb MB $d"; else echo "WOULD DELETE $mb MB $d"; fi
    done
fi
tmpc="${TEMP:-/tmp}/raylib-capture"
if [ -d "$tmpc" ]; then
    n=$(find "$tmpc" -type f -mtime +2 2>/dev/null | wc -l)
    [ "$n" -gt 0 ] && { if [ $do = 1 ]; then find "$tmpc" -type f -mtime +2 -delete 2>/dev/null; echo "DELETED $n old files in $tmpc"; else echo "WOULD DELETE $n old files in $tmpc"; fi; }
fi
# 4. worktrees (the root checkout's list; run from anywhere in the repo)
[ $wts = 1 ] || { echo "disk_sweep: $([ $do = 1 ] && echo freed || echo could free) about $total MB without worktrees (C: had $free_gb GB free)"; exit 0; }
root=$(git -C "$(dirname "$0")" rev-parse --show-toplevel 2>/dev/null) || root=.
prot='coordinator-|/worktrees/llm-bench|nogl-ubend-off|prog-|RaylibGame-(art|c9|lod|p10|space|terrain)$|playtest|pt1128|rg-release'
git -C "$root" worktree list --porcelain | awk '/^worktree /{p=substr($0,10)} /^locked/{print p}' > "${TEMP:-/tmp}/ds-locked.txt"
# (#3076) live-session guard: command lines of running processes, read once (empty if PowerShell fails: the 48 h rule still applies)
pcmd="${TEMP:-/tmp}/ds-proccmd.txt"
powershell -NoProfile -Command "Get-CimInstance Win32_Process | Select-Object -ExpandProperty CommandLine" 2>/dev/null | tr -d '\r' | tr '\\' '/' > "$pcmd" || : > "$pcmd"
[ -f "$pcmd" ] || : > "$pcmd"
now=$(date +%s)
while read -r p; do
    [ "$p" = "C:/Users/dewey/RaylibGame" ] && continue
    echo "$p" | grep -qE "$prot" && continue
    grep -qxF "$p" "${TEMP:-/tmp}/ds-locked.txt" && continue
    [ -d "$p" ] || continue
    gd=$(git -C "$p" rev-parse --absolute-git-dir 2>/dev/null)
    recent=""
    for f in "$gd/index" "$gd/HEAD"; do
        [ -f "$f" ] || continue
        m=$(stat -c %Y "$f" 2>/dev/null) || continue
        [ $((now - m)) -lt 172800 ] && recent="git index/HEAD changed $(( (now - m) / 3600 )) h ago"
    done
    if [ -n "$recent" ]; then echo "KEEP $p: $recent"; continue; fi
    if [ -s "$pcmd" ] && grep -qiF "$p" "$pcmd"; then echo "KEEP $p: a running process uses it"; continue; fi
    [ -n "$(git -C "$p" status --short 2>/dev/null | grep -vE '^\?\? (log.prev.txt|[A-Za-z0-9_.-]+\.log)$')" ] && continue
    h=$(git -C "$p" rev-parse HEAD 2>/dev/null); br=$(git -C "$p" branch --show-current)
    if git -C "$root" merge-base --is-ancestor "$h" origin/staging 2>/dev/null || { [ -n "$br" ] && [ "$(git -C "$root" rev-parse "origin/$br" 2>/dev/null)" = "$h" ]; }; then
        mb=$(du -sm "$p" 2>/dev/null | cut -f1); total=$((total + mb))
        if [ $do = 1 ]; then git -C "$root" worktree remove --force "$p" 2>&1 | tail -1; echo "REMOVED worktree $mb MB $p"; else echo "WOULD REMOVE worktree $mb MB $p"; fi
    fi
done < <(git -C "$root" worktree list --porcelain | awk '/^worktree /{print substr($0,10)}' | awk '{print length, $0}' | sort -rn | cut -d' ' -f2-)
echo "disk_sweep: $([ $do = 1 ] && echo freed || echo could free) about $total MB (C: had $free_gb GB free)"

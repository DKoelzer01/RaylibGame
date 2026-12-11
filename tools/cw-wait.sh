#!/usr/bin/env bash
# Wait for code_worker jobs to finish (#2951), so a session can end its turn instead of idling or polling.
#   tools/cw-wait.sh [--minutes N] <job-id>...        (default 60 minutes)
# Run it with run_in_background: Claude Code re-invokes the session when it exits. While it runs, it touches
# $TEMP/cw-wait-<CLAUDE_CODE_SESSION_ID>.txt every poll; the stop guard (.claude/hooks/stop-guard.ps1) lets the session
# stop while that file is fresh (< 3 min). It polls deweyserver's ~/llm/jobs/<id>/ every 30 s and exits when every job
# has a result (result.json) or ended in an error (status.json), printing one line per job; then read each with
# code_worker_status(job). Exit 0 = all done, 1 = deadline reached (some still running), 2 = usage.
set -u
minutes=60
[ "${1:-}" = "--minutes" ] && { minutes=$2; shift 2; }
[ $# -gt 0 ] || { echo "usage: tools/cw-wait.sh [--minutes N] <job-id>..." >&2; exit 2; }
for j in "$@"; do [[ "$j" =~ ^[0-9]{8}-[0-9]{9}-[0-9a-f]{4}$ ]] || { echo "cw-wait: not a job id: $j" >&2; exit 2; }; done
ssh="C:/Windows/System32/OpenSSH/ssh.exe"; [ -x "$ssh" ] || ssh=ssh # Git's ssh can't use the agent's key (sandbox.sh)
sid=$(printf '%s' "${CLAUDE_CODE_SESSION_ID:-}" | tr -cd 'A-Za-z0-9_-')
tmp=${TEMP:-/tmp}
mark="$tmp/cw-wait-${sid:-nosession}.txt"
deadline=$(( $(date +%s) + minutes * 60 ))
trap 'rm -f "$mark"' EXIT
echo "cw-wait: $# job(s), up to $minutes min; the session may stop now and is woken when they finish"
while :; do
  printf 'deadline %s jobs %s\n' "$deadline" "$*" > "$mark"
  # One line per job: "<id> <state>" with state = the result's status, error, or running/queued.
  out=$("$ssh" -o BatchMode=yes -o ConnectTimeout=10 deweyserver "cd ~/llm/jobs && for j in $*; do
      if [ -f \$j/result.json ]; then s=\$(python3 -c 'import json,sys;print(json.load(open(sys.argv[1])).get(\"status\",\"done\"))' \$j/result.json 2>/dev/null); echo \"\$j done \${s:-done}\";
      elif [ -f \$j/status.json ]; then s=\$(python3 -c 'import json,sys;print(json.load(open(sys.argv[1])).get(\"state\",\"?\"))' \$j/status.json 2>/dev/null); echo \"\$j \${s:-?}\";
      elif [ -d \$j ]; then echo \"\$j queued\"; else echo \"\$j missing\"; fi; done" 2>/dev/null)
  if [ -n "$out" ]; then
    left=$(printf '%s\n' "$out" | awk '$2 != "done" && $2 != "error" && $2 != "missing"' | wc -l)
    if [ "$left" -eq 0 ]; then printf '%s\n' "$out"; echo "cw-wait: all finished; read each with code_worker_status(job)"; exit 0; fi
  fi
  if [ "$(date +%s)" -ge "$deadline" ]; then
    printf '%s\n' "${out:-cw-wait: deweyserver did not answer}"; echo "cw-wait: deadline reached, $minutes min"; exit 1
  fi
  sleep 30
done

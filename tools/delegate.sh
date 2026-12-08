#!/bin/bash
# delegate.sh <envelope.md> [name] (12-04 pilot, user 19:07 CST): run one delegate (docs/delegates/protocol.md) on a
# Qwen4 (the PC's when free, else the shared server one; DELEGATE_MODEL, #3108), beside code_worker: no local mode, CI and
# code_worker keep running. Flags from docs/delegates/allowlist.md; no turn cap and no time cap (user 12-05 10:30 CST:
# "no reason to cap that currently"; DELEGATE_MINUTES=N sets one, 0 or unset = none). Run it with run_in_background: its exit wakes you.
# Output: the run folder (out/REPORT.md, delegate.log); last line "delegate <name>: exit <rc> ... report: <path>".
set -u
[ -f "${1:-}" ] || { echo "usage: delegate.sh <envelope.md> [name]"; exit 2; }
ENVF=$(readlink -f "$1"); NAME=${2:-$(basename "$1" .md)}
SSH=/c/Windows/System32/OpenSSH/ssh.exe
HERE=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)   # this checkout: only origin/staging is read
RUN=${DELEGATE_ROOT:-$HOME/delegates}/$NAME-$(date +%m%d-%H%M%S)
mkdir -p "$RUN/out" "$RUN/docs"
cp "$ENVF" "$RUN/out/ENVELOPE.md"
# the rules it works by, readable in its folder (it has no repo checkout: code comes from the MCP lookups)
for f in docs/delegates/protocol.md docs/delegates/allowlist.md tools/llm-bench/worker-rules.md; do
  git -C "$HERE" show "origin/staging:$f" > "$RUN/docs/$(basename "$f")" 2>/dev/null
done
KEY=$(cat "$HOME/.config/deweyserver/llm-api-key")
# (#3108) which Qwen4: DELEGATE_MODEL=auto (default) takes this PC's (Basalt on the RTX 5070, 127.0.0.1:8096) when it is
# loaded and the PC is not gaming (the presence log, #3035), else the server's. pc or server forces one. The server's is
# refused while a Basalt A/B holds it (~/llm/LOCAL_MODE: its :8095 is then a test build, restarted between runs).
pc_up() { curl -s -m 3 http://127.0.0.1:8096/health | grep -q '"loaded": true' &&
          ! tail -200 /c/Users/dewey/power-governor/pc-presence.log 2>/dev/null | grep -E ' state \S* -> ' | tail -1 | grep -q -- '-> gaming'; }
srv_up() { curl -sf -m 5 http://192.168.4.29:8095/health >/dev/null &&
           ! "$SSH" -o BatchMode=yes -o ConnectTimeout=5 deweyserver 'test -f ~/llm/LOCAL_MODE' < /dev/null; }
case "${DELEGATE_MODEL:-auto}" in
  pc) pc_up || { echo "delegate $NAME: the PC's Qwen4 (127.0.0.1:8096) is not up or the PC is gaming; not started"; exit 3; }; WHERE=pc ;;
  server) srv_up || { echo "delegate $NAME: the server's Qwen4 (:8095) is down or in a Basalt A/B (LOCAL_MODE); not started"; exit 3; }; WHERE=server ;;
  *) if pc_up; then WHERE=pc; elif srv_up; then WHERE=server
     else echo "delegate $NAME: no Qwen4 free (PC down or gaming; server down or in an A/B); not started"; exit 3; fi ;;
esac
echo "$WHERE" > "$RUN/model"

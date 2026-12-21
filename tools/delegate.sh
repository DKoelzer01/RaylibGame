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
# delegate-1's MCP config; the token goes from the server straight into the file, never to stdout
tok=$("$SSH" -o BatchMode=yes deweyserver 'cat ~/mcp-stack/secrets/delegate-1.token')
[ -n "$tok" ] || { echo "delegate $NAME: no delegate token"; exit 4; }
( umask 077; printf '{"mcpServers":{"deweyserver":{"type":"http","url":"https://mcp.tail68a71f.ts.net/mcp","headers":{"Authorization":"Bearer %s"}}}}' "$tok" > "$RUN/mcp.json" )
unset tok
if [ "$WHERE" = pc ]; then export ANTHROPIC_BASE_URL=http://127.0.0.1:8096 M=qwen4-pc   # direct (no proxy, no Langfuse trace)
else export ANTHROPIC_BASE_URL=http://192.168.4.29:8099 M=qwen4-shared; fi
export ANTHROPIC_AUTH_TOKEN="$KEY"
export ANTHROPIC_MODEL=$M ANTHROPIC_DEFAULT_HAIKU_MODEL=$M ANTHROPIC_DEFAULT_SONNET_MODEL=$M ANTHROPIC_DEFAULT_OPUS_MODEL=$M
# code_worker_wait blocks up to 15 min: the default 300 s MCP timeout cut it off (pilot run 2, kb_propose #11)
export MCP_TOOL_TIMEOUT=960000
# Reply and thinking caps (user 12-09): 16384 matched llm-small's default and long delegate replies slowed every
# other caller overnight (about 170 requests over a minute, all during delegate runs). Undo: set them back.
export CLAUDE_CODE_DISABLE_NONESSENTIAL_TRAFFIC=1 CLAUDE_LOCAL=1 CLAUDE_CODE_MAX_CONTEXT_TOKENS=131072 CLAUDE_CODE_MAX_OUTPUT_TOKENS=8192
export MAX_THINKING_TOKENS=2048
PROMPT="$(cat "$RUN/out/ENVELOPE.md")

You are a delegate: the protocol is docs/protocol.md and the chunk rules docs/worker-rules.md in this folder;
read both first. Do the task above with the deweyserver MCP tools (kb_*, code_find/code_body/code_refs/code_grep,
spec_lint, code_worker, code_worker_status, code_worker_batch). Never guess a name, type or value: look it up. Save each
chunk's final spec to out/chunks/<chunk>.md, then queue the chunks as ONE code_worker batch named in the envelope (or
$NAME). Do NOT wait for the jobs: as soon as the batch is queued, write the report to out/REPORT.md in the protocol's
format (status: queued, every job id, the batch name) and stop. The reviewer collects the batch, reads every diff and
resubmits a chunk from its saved spec. If code_worker refuses a chunk (for example 4 of your jobs already waiting), list
it under Not done with its spec file. You cannot push, label or edit the repo: the reviewer applies your batch."
start=$(date +%s)
cd "$RUN" && timeout "${DELEGATE_MINUTES:-0}m" claude -p "$PROMPT" \
  --autocompact 110000 \
  --permission-mode dontAsk \
  --tools "Read,Grep,Glob,Write,Edit" \
  --allowedTools Read Grep Glob "Write(/out/**)" "Edit(/out/**)" mcp__deweyserver \
  --strict-mcp-config --mcp-config "$RUN/mcp.json" \
  --setting-sources "" < /dev/null > "$RUN/delegate.log" 2>&1
rc=$?
rm -f "$RUN/mcp.json"
st=$(grep -m1 -i '^status:' "$RUN/out/REPORT.md" 2>/dev/null)
echo "delegate $NAME ($WHERE model): exit $rc after $(( ($(date +%s) - start) / 60 )) min; ${st:-no status line}; report: $RUN/out/REPORT.md"
exit $rc

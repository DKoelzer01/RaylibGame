#!/bin/bash
# claude-local.sh [claude args...] (#2929): Claude Code on the local model (deweyserver llm-router :8098, local mode).
#   claude-local.sh [args]   start local mode if it is off (waits for running CI jobs; pauses CI and code_worker), then claude
#   claude-local.sh off      give the GPUs back to CI and code_worker
#   claude-local.sh status
# LOCAL_MODEL picks the model (default qwen3.6-35b-a3b). CLAUDE.md, hooks, permission prompts and MCP servers apply as
# usual; claude.ai connectors and WebSearch do not. The local model is far weaker than Claude: keep tasks small and
# check every command before you allow it.
set -u
# started by double-click or from a shell in C:/Windows: work from the home folder instead (#2929)
case "$(pwd)" in /c/[Ww][Ii][Nn][Dd][Oo][Ww][Ss]*) cd "$HOME" ;; esac
SSH=/c/Windows/System32/OpenSSH/ssh.exe
case "${1:-}" in
  off|status) exec "$SSH" deweyserver "~/llm/local-mode.sh $1" ;;
esac
KEYF="$HOME/.config/deweyserver/llm-api-key"
[ -s "$KEYF" ] || { echo "claude-local: no API key in $KEYF"; exit 1; }
KEY=$(cat "$KEYF")
MODEL="${LOCAL_MODEL:-qwen3.6-35b-a3b}"
serving() { curl -s -m 5 -H "Authorization: Bearer $KEY" http://192.168.4.29:8098/models | grep -q "\"$MODEL\""; }
if ! serving; then
  echo "claude-local: starting local mode on deweyserver (waits for running CI jobs, up to 30 min)..."
  "$SSH" deweyserver "~/llm/local-mode.sh on $MODEL" || { echo "claude-local: local mode did not start"; exit 1; }
  serving || { echo "claude-local: llm-router does not serve $MODEL"; exit 1; }
fi
# (#2948) through llm-proxy (LiteLLM :8099), which passes /v1/messages to the router and traces each request to Langfuse
export ANTHROPIC_BASE_URL=http://192.168.4.29:8099
export ANTHROPIC_AUTH_TOKEN="$KEY"
export ANTHROPIC_MODEL="$MODEL" ANTHROPIC_DEFAULT_HAIKU_MODEL="$MODEL" ANTHROPIC_DEFAULT_SONNET_MODEL="$MODEL" ANTHROPIC_DEFAULT_OPUS_MODEL="$MODEL"
export CLAUDE_CODE_DISABLE_NONESSENTIAL_TRAFFIC=1
# RaylibGame hooks and CLAUDE.md: no code_worker rule, machine slot or stop guard in local mode (#2929)
export CLAUDE_LOCAL=1
# the router serves 128K (router-presets.ini): declare it, so Claude Code stops assuming its default window
export CLAUDE_CODE_MAX_CONTEXT_TOKENS=131072
# replies up to 16K: plenty for a 35B model, and well inside the room left at the compaction point
export CLAUDE_CODE_MAX_OUTPUT_TOKENS=16384
# (#3020) code_worker_wait holds an MCP call open up to 15 min; Claude Code's default MCP timeout cut a 60 s wait
# (measured 2026-12-04), 600000 ms let a 120 s wait return. 16 min covers the tool's 15 min cap.
export MCP_TOOL_TIMEOUT="${MCP_TOOL_TIMEOUT:-960000}"
# (#2995) compaction: the auto-compact window is set with --autocompact (minimum 100K); compaction fires ~24.5K below it
# (measured: window 100000 -> compacted at 75,478). 131072 -> ~106K, so a 16K reply still fits under the router's 131072.
# The env vars alone did not do it: an ops bench run reached 130,180 of 131,072 tokens without compacting.
# Manual only: DISABLE_AUTO_COMPACT=1 claude-local (then /compact yourself before ~120K, or the router refuses requests).
# standing rules for every local session, in any folder (claude-local-rules.md next to this script), and local-only
# settings (claude-local-settings.json: the research and triage tools, which spend Claude API money, always ask first)
D="$(dirname "$0")"
ARGS=(--autocompact "${LOCAL_AUTOCOMPACT:-131072}")
[ -f "$D/claude-local-rules.md" ] && ARGS+=(--append-system-prompt-file "$D/claude-local-rules.md")
[ -f "$D/claude-local-settings.json" ] && ARGS+=(--settings "$D/claude-local-settings.json")
exec claude "${ARGS[@]}" "$@"

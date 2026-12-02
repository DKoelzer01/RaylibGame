#!/bin/bash
# claude-local.sh [claude args...] (#2929): Claude Code on the local model (deweyserver llm-router :8098, local mode).
# Start local mode first: ssh deweyserver ~/llm/local-mode.sh on [model]. LOCAL_MODEL picks the model
# (default qwen3.6-35b-a3b). The repo's CLAUDE.md, hooks, permission prompts and MCP servers apply as usual.
# The local models are far weaker than Claude: keep tasks small and check every change.
set -u
KEYF="$HOME/.config/deweyserver/llm-api-key"
[ -s "$KEYF" ] || { echo "claude-local: no API key in $KEYF"; exit 1; }
KEY=$(cat "$KEYF")
MODEL="${LOCAL_MODEL:-qwen3.6-35b-a3b}"
if ! curl -s -m 5 -H "Authorization: Bearer $KEY" http://192.168.4.29:8098/models | grep -q "\"$MODEL\""; then
  echo "claude-local: llm-router does not serve $MODEL: local mode is off? ssh deweyserver ~/llm/local-mode.sh on $MODEL"
  exit 1
fi
export ANTHROPIC_BASE_URL=http://192.168.4.29:8098
export ANTHROPIC_AUTH_TOKEN="$KEY"
export ANTHROPIC_MODEL="$MODEL" ANTHROPIC_DEFAULT_HAIKU_MODEL="$MODEL" ANTHROPIC_DEFAULT_SONNET_MODEL="$MODEL" ANTHROPIC_DEFAULT_OPUS_MODEL="$MODEL"
export CLAUDE_CODE_DISABLE_NONESSENTIAL_TRAFFIC=1
exec claude "$@"

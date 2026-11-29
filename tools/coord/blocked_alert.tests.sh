#!/bin/bash
# (#2467) blocked_alert.sh against a stub `claude` and fixture transcripts. bash tools/coord/blocked_alert.tests.sh; exit 0 = ok
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/bin" "$tmp/home/.claude/projects/p"
fail=0
cat > "$tmp/bin/claude" <<EOT
#!/bin/bash
[ "\$1" = agents ] && cat "$tmp/agents.json"
EOT
chmod +x "$tmp/bin/claude"
agent() { printf '{"kind":"background","name":"%s","sessionId":"%s","status":"%s"}' "$1" "$2" "$3"; }
echo "[$(agent Prompty sp busy),$(agent Asky sq idle),$(agent Busy sb busy),$(agent Fine sf idle)]" > "$tmp/agents.json"
P="$tmp/home/.claude/projects/p"
echo '{"type":"assistant","message":{"content":[{"type":"tool_use","name":"Bash"}]}}' > "$P/sp.jsonl"
{ echo '{"type":"assistant","message":{"content":[{"type":"text","text":"Which should I take first?"}]}}'; echo '{"type":"attachment"}'; echo '{"type":"file-history-snapshot"}'; echo '{"type":"mode"}'; } > "$P/sq.jsonl" # records after the last message
echo '{"type":"assistant","message":{"content":[{"type":"text","text":"Which one?"}]}}' > "$P/sb.jsonl"
echo '{"type":"assistant","message":{"content":[{"type":"text","text":"All done."}]}}' > "$P/sf.jsonl"
run() { HOME="$tmp/home" PATH="$tmp/bin:$PATH" BLOCKED_MINUTES=$1 BLOCKED_STATE="$tmp/st/state" bash "$root/tools/coord/blocked_alert.sh" --dry; }
has() { if grep -q "$2" <<< "$3"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
hasnt() { if grep -q "$2" <<< "$3"; then echo "FAIL $1"; fail=1; else echo "ok   $1"; fi; }

out=$(run 0)
has   "a tool call with no result is reported" "Prompty: no progress" "$out"
has   "an idle session's unanswered question is reported" "Asky: a question" "$out"
hasnt "a busy session asking a question is not" "Busy" "$out"
hasnt "a plain last message is not" "Fine" "$out"
out=$(run 0); hasnt "the same stall alerts once" "Prompty" "$out"
rm -rf "$tmp/st"; out=$(run 60); hasnt "nothing is reported before the threshold" "blocked_alert" "$out"
exit $fail

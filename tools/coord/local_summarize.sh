#!/bin/bash
# local_summarize.sh <run-dir> <slug> [agent name] (day-report, #2834): one agent's summary from the local model
# (Qwen3.5-9B, llm-small on deweyserver; no Anthropic usage) in the shape of .claude/skills/day-report/summarize-brief.md.
# Reads <run>/digest/<slug>.md and <run>/prs.json, writes <run>/summary/<slug>.json (jq-validated); prints one line.
# The digest (30-80 KB) is trimmed to ~55,000 chars so it fits the model's 32K-token slot with the brief and the answer:
# header and PR list whole, commits, capture paths, the newest long reports and messages, the user's prompts without
# tool noise. "images" stays [] (the local model does not check pictures): pick them as the brief's rule 6 says.
# The request goes through ssh to deweyserver (the API key stays there). Env: LLM_SSH (default claude@deweyserver).
set -euo pipefail
RUN=$1; SLUG=$2; AGENT=${3:-$SLUG}
DIG="$RUN/digest/$SLUG.md"; OUT="$RUN/summary/$SLUG.json"
SSH=${LLM_SSH:-claude@deweyserver}
# Windows OpenSSH holds this PC's deweyserver key; Git Bash's own ssh does not
SSHBIN=ssh; [ -x /c/Windows/System32/OpenSSH/ssh.exe ] && SSHBIN=/c/Windows/System32/OpenSSH/ssh.exe
[ -f "$DIG" ] || { echo "no digest $DIG"; exit 1; }
mkdir -p "$RUN/summary"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT

# --- trim: per section a char budget; "tail" keeps the newest (end) of a section, "head" its start
awk '
  function flush() { if (name != "") sec[name] = buf; buf = "" }
  /^## / { flush(); name = substr($0, 4); order[++n] = name; next }
  name == "" { head = head $0 "\n"; next }
  name ~ /^What the user/ && /task-notification|Stop hook feedback|artifact-content|system-reminder|summarized conversation/ { next }
  { buf = buf $0 "\n" }
  END {
    flush()
    printf "%s", head
    for (i = 1; i <= n; i++) {
      s = sec[order[i]]; lim = 4000; tail = 1
      if (order[i] ~ /^PRs/)            { lim = 3000; tail = 0 }
      if (order[i] ~ /^What the user/)  { lim = 5000; tail = 0 }
      if (order[i] ~ /^Long reports/)   { lim = 30000 }
      if (order[i] ~ /^Messages/)       { lim = 7000 }
      if (order[i] ~ /^Commands/)       { lim = 6000 }
      if (order[i] ~ /^Capture/)        { lim = 3000; tail = 0 }
      if (length(s) > lim) s = (tail ? "[...older part cut...]\n" substr(s, length(s) - lim + 1) : substr(s, 1, lim) "\n[...cut...]\n")
      printf "## %s\n%s", order[i], s
    }
  }' "$DIG" > "$tmp/digest.md"

# --- the PRs this digest names, one line each, from prs.json
grep -o '#[0-9]\{3,5\}' "$DIG" | tr -d '#' | sort -un > "$tmp/nums"
jq -r --slurpfile n <(jq -R 'tonumber' "$tmp/nums" | jq -s .) '
  (if type == "array" then . else [.[]] end)[] | select(.number as $x | $n[0] | index($x))
  | "#\(.number) \(.title) [\(.state)\(if .mergedAt then " " + .mergedAt[:16] else "" end), +\(.additions)/-\(.deletions)]"' \
  "$RUN/prs.json" > "$tmp/prs.txt" 2>/dev/null || : > "$tmp/prs.txt"

SYS="You write the summary of one agent of the RaylibGame project (a C++ raylib planet survival game) for the project owner, \
who reads it as one tab of a report. Agent: $AGENT. Use only facts in the digest and the PR list: no invented numbers or PRs. \
Rules: every PR or issue number in prose carries a short title in parentheses, e.g. \"#2806 (transmutation circle strain)\", \
titles from the PR list; in \"prs\" arrays use bare integers. Group PRs into 4-12 pieces of work, biggest first; say merged or \
open (the PR list's state) and how it was verified. \"numbers\": 3-10 figures that matter (perf, before/after, pass counts, sizes), \
each with its source in \"note\", units in \"value\"; none if the digest has none. \"decisions\": design decisions or rulings with \
the reason, by agent, user or coordinator; quote the user when the digest does. \"open\": what is still in progress or blocked. \
\"incidents\": what went wrong and the fix ([] if none). Plain, concrete, short sentences. The digest is raw: reports repeat \
each other and some describe work from before the period. Answer with the JSON object only."
SCHEMA='{"type":"object","required":["agent","headline","summary","work","numbers","decisions","images","open","incidents"],
 "properties":{"agent":{"type":"string"},"headline":{"type":"string"},"summary":{"type":"string"},
 "work":{"type":"array","items":{"type":"object","required":["title","detail","prs","merged"],"properties":{"title":{"type":"string"},"detail":{"type":"string"},"prs":{"type":"array","items":{"type":"integer"}},"merged":{"type":"boolean"}}}},
 "numbers":{"type":"array","items":{"type":"object","required":["label","value","note"],"properties":{"label":{"type":"string"},"value":{"type":"string"},"note":{"type":"string"}}}},
 "decisions":{"type":"array","items":{"type":"object","required":["decision","why","by"],"properties":{"decision":{"type":"string"},"why":{"type":"string"},"by":{"type":"string"}}}},
 "images":{"type":"array","maxItems":0},"open":{"type":"array","items":{"type":"string"}},"incidents":{"type":"array","items":{"type":"string"}}}}'
jq -n --arg sys "$SYS" --rawfile d "$tmp/digest.md" --rawfile p "$tmp/prs.txt" --argjson schema "$SCHEMA" '{
  messages: [{role: "system", content: $sys},
             {role: "user", content: ("PR list:\n" + $p + "\nDigest:\n" + $d)}],
  max_tokens: 3500, temperature: 0.2, chat_template_kwargs: {enable_thinking: false},
  response_format: {type: "json_schema", json_schema: {name: "summary", schema: $schema}}}' > "$tmp/req.json"

t0=$(date +%s)
"$SSHBIN" -o BatchMode=yes "$SSH" 'curl -s -m 600 -H "Authorization: Bearer $(cat ~/llm/secrets/api-key)" -H "Content-Type: application/json" localhost:8095/v1/chat/completions -d @-' \
  < "$tmp/req.json" > "$tmp/resp.json"
if ! jq -e '.choices[0].message.content' "$tmp/resp.json" >/dev/null 2>&1; then
  echo "local model failed: $(head -c 300 "$tmp/resp.json")"; exit 1
fi
jq -r '.choices[0].message.content' "$tmp/resp.json" | jq . > "$tmp/raw.json" || { echo "the model's answer is not valid JSON"; exit 1; }
# The 9B ignores the PR states and leaves numbers bare, so fix both from prs.json: "merged" is true when every PR of a
# work item merged, and a bare "#N" of a known PR gets its title in parentheses (titles lose their "(#issue)" tail).
jq --slurpfile prs "$RUN/prs.json" '
  ($prs[0] | (if type == "array" then . else [.[]] end) | map({key: (.number | tostring), value: .}) | from_entries) as $P
  | def titled: gsub("#(?<n>[0-9]{3,5})(?! \\()"; "#\(.n)" + (if $P[.n] then " (" + ($P[.n].title | sub(" \\(#[0-9, #]+\\)$"; "")) + ")" else "" end));
  .headline |= titled | .summary |= titled
  | .work |= map(.title |= titled | .detail |= titled
                 | if (.prs | length) > 0 and all(.prs[]; $P[tostring]) then .merged = all(.prs[]; $P[tostring].state == "MERGED") else . end)
  | .decisions |= map(.decision |= titled | .why |= titled)
  | .open |= map(titled) | .incidents |= map(titled)' "$tmp/raw.json" > "$OUT"
echo "wrote $OUT ($(jq '.work | length' "$OUT") work items, 0 images; $(jq -r '.usage.prompt_tokens' "$tmp/resp.json") prompt tokens, $(( $(date +%s) - t0 )) s, local model)"

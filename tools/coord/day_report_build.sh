#!/usr/bin/env bash
# Day report, step 3 (#2828): merge tokens.json + the agents' summary/*.json + summary/_exec.json into <run>/out/data.json
# and copy the page template to <run>/out/index.html. Publish <run>/out with the Artifact tool (see the day-report skill).
#   tools/coord/day_report_build.sh <run> "<title>" "<period label>"
set -euo pipefail
RUN=${1:?usage: day_report_build.sh <run> <title> <period label>}; TITLE=${2:-Day Report}; PERIOD=${3:-}
TPL="$(dirname "$0")/../../.claude/skills/day-report/template.html"
mkdir -p "$RUN/out/img" "$RUN/summary"
slug() { printf '%s' "$1" | tr -d '\r' | tr -c 'A-Za-z0-9' '-' | tr 'A-Z' 'a-z' | sed 's/-*$//'; }

# One object per summary file, keyed by slug; an agent without a summary still gets a tab (tokens only).
T=$(mktemp -d)
for f in "$RUN"/summary/*.json; do [ "$(basename "$f")" = _exec.json ] && continue; [ -f "$f" ] || continue
  jq -c --arg k "$(basename "$f" .json)" '{key:$k, value:.}' "$f"; done | jq -s 'from_entries' > "$T/sums.json"
[ -s "$T/sums.json" ] || echo '{}' > "$T/sums.json"
[ -f "$RUN/summary/_exec.json" ] && cp "$RUN/summary/_exec.json" "$T/exec.json" || echo '{}' > "$T/exec.json"
[ -f "$RUN/prs.json" ] && cp "$RUN/prs.json" "$T/prs.json" || echo '[]' > "$T/prs.json"

jq --arg title "$TITLE" --arg period "$PERIOD" --slurpfile sums_a "$T/sums.json" --slurpfile exec_a "$T/exec.json" --slurpfile prs_a "$T/prs.json" '
  def slug: gsub("[^A-Za-z0-9]+";"-") | ascii_downcase | sub("-+$";"");
  ($sums_a[0]) as $sums | ($exec_a[0]) as $exec | ($prs_a[0]) as $prs |
  { title:$title, period_label:$period, since:.since, until:.until, total:.total, exec:$exec,
    pr_total: ($prs|length), pr_merged: ($prs|map(select(.state=="MERGED"))|length),
    method: "Tokens come from the Claude transcripts of every session and subagent in the period (one turn per API message). New tokens = fresh input + cache writes + output. Cache reads are the context re-read on every turn, so they are shown apart. The activity split divides each turn'"'"'s new tokens over the tools it called. Summaries were written by subagents from each agent'"'"'s transcript and the GitHub PR data.",
    agents: [ .agents[] | . as $a | (($sums[($a.name|slug)]) // {}) as $s | $a + {headline:($s.headline // ""), summary:($s.summary // ""), work:($s.work // []), numbers:($s.numbers // []), decisions:($s.decisions // []), images:($s.images // []), open:($s.open // []), incidents:($s.incidents // [])} ] }
' "$RUN/tokens.json" > "$RUN/out/data.json"
cp "$TPL" "$RUN/out/index.html"

# Files map for the Artifact call: every image under out/img plus data.json.
( cd "$RUN/out" && find img -type f 2>/dev/null | sort ) | jq -R . | jq -s --arg p "$RUN/out" 'map({key:., value:($p+"/"+.)}) + [{key:"data.json", value:($p+"/data.json")}] | from_entries' > "$RUN/out/files.json"
echo "built $RUN/out ($(jq '.agents|length' "$RUN/out/data.json") agents, $(jq 'length' "$RUN/out/files.json") files)"

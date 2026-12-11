#!/usr/bin/env bash
# Day report, step 1 (#2828): token spend and per-agent facts from the Claude transcripts.
#   tools/coord/day_digest.sh <since> [until] [outdir]
# since/until: ISO with an offset ("2026-11-30T09:03:00-06:00"; this shell runs in UTC, so a bare "09:03" is read as UTC) or anything `date -d` takes.
# Writes <outdir>/tokens.json (per agent: tokens by category, model, tool and hour; subagent list) and
# <outdir>/digest/<agent>.md (PRs, prompts, reports, messages, captures: the input for the summary step).
# Needs only bash, jq and GNU date. A turn is one API message (entries sharing a message id are one turn);
# subagent transcripts count towards the session that spawned them. Cache reads are listed apart: they are
# re-reads of the context, not new work.
set -euo pipefail

since_in=${1:?usage: day_digest.sh <since> [until] [outdir]}
until_in=${2:-now}
iso() { date -u -d "$1" +%Y-%m-%dT%H:%M:%SZ; }
SINCE=$(iso "$since_in"); UNTIL=$(iso "$until_in")
OUT=${3:-build/dayreport/$(date +%Y-%m-%d_%H%M)}
PROJ=${CLAUDE_PROJECTS:-$HOME/.claude/projects}
mkdir -p "$OUT/digest" "$OUT/parts"
rm -f "$OUT"/parts/*.json

# Files touched since SINCE (mtime is the last write, so a file older than SINCE has nothing in range).
mapfile -t files < <(find "$PROJ" -name '*.jsonl' -newermt "$SINCE" 2>/dev/null | sort)
echo "day_digest: $SINCE .. $UNTIL, ${#files[@]} transcripts" >&2

# One record per transcript: {agent, sub, desc, turns[], events[]}.
# $sub=true for files under <session>/subagents/. Agent = the session's name; subagents inherit their parent's.
read -r -d '' PER_FILE <<'JQ' || true
def inrange: (.timestamp // "") as $t | $t >= $since and $t < $until;
def txt: if type=="string" then . else ([.[]?|select(.type=="text")|.text]|join("\n")) end;
{
  name: ([.[]|select(.type=="custom-title" or .type=="agent-name")|(.customTitle // .agentName)]|last),
  turns: (
    [.[]|select(.type=="assistant" and (.message.usage!=null) and inrange)]
    | group_by(.message.id)
    | map({
        t: (.[0].timestamp), m: (.[-1].message.model // "?"), u: (.[-1].message.usage),
        tools: ([.[].message.content[]?|select(.type=="tool_use")|.name]|unique)
      })
    | map(select(.m!="<synthetic>"))
  ),
  prs: ([.[]|select(.type=="pr-link" and inrange)|.prNumber]|unique),
  prompts: ([.[]|select(.type=="user" and inrange and (.isSidechain|not) and (.message.content|type=="string"))
             |{t:.timestamp, x:(.message.content|.[0:400])}]),
  reports: ([.[]|select(.type=="assistant" and inrange)|.message.content[]?|select(.type=="text")
             |select((.text|length)>500)|{t:"", x:(.text|.[0:1800])}]),
  msgs: ([.[]|select(.type=="assistant" and inrange)|.message.content[]?
          |select(.type=="tool_use" and .name=="SendMessage")|.input|{to:.to, x:((.message//"")|tostring|.[0:500])}]),
  caps: ([.[]|select(inrange)|tostring|scan("[A-Za-z]:[\\\\/]+claude-media[\\\\/]+[A-Za-z0-9_./\\\\ -]{4,160}\\.(?:png|gif|jpg)")]|unique),
  commits: ([.[]|select(.type=="assistant" and inrange)|.message.content[]?
             |select(.type=="tool_use" and .name=="Bash")|.input.command//""|select(test("git commit"))|.[0:200]]|.[0:40])
}
JQ

i=0
for f in "${files[@]}"; do
  i=$((i+1))
  rel=${f#"$PROJ"/}
  dir=${rel%%/*}                       # project folder = fallback agent name
  sub=false; desc=""; atype=""; amodel=""
  case "$rel" in */subagents/*)
    sub=true
    meta="${f%.jsonl}.meta.json"
    if [ -f "$meta" ]; then
      desc=$(jq -r '.description // ""' "$meta"); atype=$(jq -r '.agentType // ""' "$meta")
    fi
    sess=$(basename "$(dirname "$(dirname "$f")")") ;;
  *) sess=$(basename "${f%.jsonl}") ;;
  esac
  jq -s --arg since "$SINCE" --arg until "$UNTIL" --arg dir "$dir" --arg sess "$sess" \
        --argjson sub "$sub" --arg desc "$desc" --arg atype "$atype" "($PER_FILE) + {dir:\$dir, sess:\$sess, sub:\$sub, desc:\$desc, atype:\$atype}" \
        "$f" > "$OUT/parts/$i.json" 2>/dev/null || echo "day_digest: skipped $rel" >&2
done

# Subagent files carry no name: take the parent session's, found in the main transcript with the same session id.
jq -s '
  (map(select(.sub|not)|{key:.sess, value:(.name // .dir)})|from_entries) as $names
  | map(. + {agent: (if .sub then ($names[.sess] // .dir) else (.name // .dir) end)})
  | map(select((.turns|length)>0 or (.prs|length)>0 or (.prompts|length)>0))
' "$OUT"/parts/*.json > "$OUT/all.json"

jq --arg since "$SINCE" --arg until "$UNTIL" '
  def sum(f): map(f)|add // 0;
  def cat: {in: ([.[].u.input_tokens]|add // 0), cw: ([.[].u.cache_creation_input_tokens]|add // 0),
            cr: ([.[].u.cache_read_input_tokens]|add // 0), out: ([.[].u.output_tokens]|add // 0)};
  def tools_split: # new tokens (in+cache write+out) of each turn split over the tools it called
    [.[]| (.u.input_tokens + .u.cache_creation_input_tokens + .u.output_tokens) as $n
        | (if (.tools|length)==0 then ["(text and thinking)"] else .tools end) as $ts
        | $ts[] | {k:., v:($n/($ts|length)), c:1}]
    | group_by(.k) | map({tool:.[0].k, tokens:(sum(.v)|floor), calls:(sum(.c))}) | sort_by(-.tokens);
  def tool_group: if .=="(text and thinking)" then "text and thinking"
        elif startswith("mcp__") then "MCP lookups and board" elif .=="Bash" or .=="PowerShell" then "shell (builds, tests, git)"
        elif .=="Read" or .=="Grep" or .=="Glob" then "reading code" elif .=="Edit" or .=="Write" then "editing"
        elif .=="Agent" or .=="SendMessage" or .=="Workflow" then "delegation and messages" else "other tools" end;
  . as $all
  | ($all|map(.agent)|unique) as $agents
  | {since:$since, until:$until,
     agents: [ $agents[] as $a
       | ($all|map(select(.agent==$a))) as $fs
       | ($fs|map(.turns[])) as $turns
       | { name:$a,
           sessions: ($fs|map(select(.sub|not)|.sess)|unique|length),
           subagent_runs: ($fs|map(select(.sub))|length),
           turns: ($turns|length),
           tokens: ($turns|cat),
           main: ($fs|map(select(.sub|not)|.turns[])|cat),
           sub:  ($fs|map(select(.sub)|.turns[])|cat),
           by_model: ($turns|group_by(.m)|map({model:.[0].m, turns:length} + cat)|sort_by(-(.in+.cw+.out))),
           by_tool: ($turns|tools_split),
           by_group: ($turns|tools_split|map({g:(.tool|tool_group), tokens:.tokens})|group_by(.g)|map({group:.[0].g, tokens:(sum(.tokens))})|sort_by(-.tokens)),
           by_hour: ($turns|group_by(.t[0:13])|map({hour:.[0].t[0:13], turns:length} + cat)),
           subagents: ($fs|map(select(.sub)|{desc, type:.atype, model:(.turns[0].m // "?"), turns:(.turns|length), tokens:(.turns|cat)})
                       |sort_by(-(.tokens.in+.tokens.cw+.tokens.out))),
           prs: ($fs|map(.prs[])|unique),
           first: ($turns|map(.t)|min), last: ($turns|map(.t)|max) } ]
       | sort_by(-(.tokens.in+.tokens.cw+.tokens.out))
    }
  | .total = {in:(.agents|sum(.tokens.in)), cw:(.agents|sum(.tokens.cw)), cr:(.agents|sum(.tokens.cr)), out:(.agents|sum(.tokens.out))}
' "$OUT/all.json" > "$OUT/tokens.json"

# Per-agent digests for the summary step.
jq -r '.[]|.agent' "$OUT/all.json" | tr -d '\r' | sort -u | while read -r a; do
  slug=$(printf '%s' "$a" | tr -c 'A-Za-z0-9' '-' | tr 'A-Z' 'a-z' | sed 's/-*$//')
  jq -r --arg a "$a" --arg since "$SINCE" --arg until "$UNTIL" '
    map(select(.agent==$a)) as $fs
    | "# \($a)  (\($since) .. \($until))\n",
      "Sessions: \($fs|map(select(.sub|not)|.sess)|unique|length), subagent runs: \($fs|map(select(.sub))|length)\n",
      "## PRs opened or touched\n\($fs|map(.prs[])|unique|map("#\(.)")|join(", "))\n",
      "## Subagents\n\($fs|map(select(.sub)|"- [\(.atype)] \(.desc)")|unique|join("\n"))\n",
      "## What the user or coordinator asked (prompts, first 400 chars)\n\($fs|map(.prompts[])|sort_by(.t)|map("- \(.t[0:16]) \(.x|gsub("\n";" "))")|.[0:25]|join("\n"))\n",
      "## Long reports the agent wrote (>500 chars, first 1800 chars)\n\($fs|map(.reports[])|map("---\n\(.x)")|.[0:30]|join("\n"))\n",
      "## Messages it sent\n\($fs|map(.msgs[])|map("- to \(.to): \(.x|gsub("\n";" "))")|.[0:40]|join("\n"))\n",
      "## Commands that committed\n\($fs|map(.commits[])|unique|.[0:30]|join("\n"))\n",
      "## Capture and image paths it mentioned\n\($fs|map(.caps[])|unique|.[0:60]|join("\n"))\n"
  ' "$OUT/all.json" > "$OUT/digest/$slug.md"
done

jq -r '"day_digest: \(.agents|length) agents; new tokens (in+cache write+out) \(.total.in+.total.cw+.total.out); cache reads \(.total.cr)"' "$OUT/tokens.json" >&2
echo "$OUT"

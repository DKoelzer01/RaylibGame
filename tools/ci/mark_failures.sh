#!/bin/bash
# The failures of a self-hosted run, each marked "known (#N)" from tools/ci/known_failures.txt or "NEW" (#1479), into the
# job summary (or stdout). The matching is the runner-check skill's (.claude/skills/runner-check/scripts/runner_check.sh):
# a "-> FAIL" line is known when it matches a line's extended regex (the text before the first '|').
#   tools/ci/mark_failures.sh [--verdict <rc dir>] <log or folder>...      (folders are searched for *.log)
#   (#2293) folders are also searched for results.json files whose verdict is RUNNING (a scenario hung when its step ended)
# Without --verdict: exit 0 always (labels only).
# (#2120) With --verdict: the scenario steps only report (continue-on-error), and this decides the job. It exits 1 when
# a scenario failed with no known line matching its result line, including a scenario that died before printing one
# (the runner's "scenario: === NAME FAIL" with no "scenario: NAME -> " line), or when a scenario step's exit code
# (<rc dir>/rc-*.txt, "<log name> <code>") is non-zero while its log lists no failed scenario (the run itself broke), or
# when a scenario was still RUNNING with no known line.
root=$(cd "$(dirname "$0")/../.." && pwd)
# (#1946) this checkout's list plus staging's, so entries added there since the branch was cut count too
knownText=$(bash "$root/tools/ci/known_list.sh")
out="${GITHUB_STEP_SUMMARY:-/dev/stdout}"
rcDir=""
if [ "${1:-}" = --verdict ]; then rcDir="$2"; shift 2; fi
files=()
for a in "$@"; do
  if [ -d "$a" ]; then while IFS= read -r f; do files+=("$f"); done < <(find "$a" -name '*.log' -type f 2>/dev/null)
  elif [ -f "$a" ]; then files+=("$a"); fi
done
# The known line's issue ("#N") a line matches, or nothing.
knownIssue() {
  local pat issue note
  while IFS='|' read -r pat issue note; do
    pat=$(echo "$pat" | sed 's/[[:space:]]*$//'); [[ -z "$pat" || "$pat" == \#* ]] && continue
    if echo "$1" | grep -Eq "$pat"; then echo $issue; return; fi
  done <<< "$knownText"
}
results=()
for a in "$@"; do
  if [ -d "$a" ]; then while IFS= read -r f; do results+=("$f"); done < <(find "$a" -name results.json -type f 2>/dev/null)
fi
done
new=0; old=0; body=""
running_lines() { # (#2293) a results.json with verdict RUNNING (not a list run's combined file): one FAIL line
  local f name
  for f in "${results[@]}"; do
    grep -q '^  "runs": \[' "$f" && continue
    grep -q '"verdict": "RUNNING"' "$f" || continue
    name=$(grep -m1 '"scenario"' "$f" | tr -d '\r' | sed 's/.*"scenario": *"\([^"]*\)".*/\1/')
    echo "scenario: $name -> FAIL: still RUNNING when the job ended (hung: its step timed out or was cancelled)"
  done
}
if [ $(( ${#files[@]} + ${#results[@]} )) -gt 0 ]; then
  while IFS= read -r line; do
    issue=$(knownIssue "$line")
    if [ -z "$issue" ]; then tag="NEW"; new=$((new + 1)); else tag="known $issue"; old=$((old + 1)); fi
    body+="- **[$tag]** \`$line\`"$'\n'
  done < <({ [ ${#files[@]} -gt 0 ] && cat "${files[@]}" | tr -d '\r' | grep -E -- '-> FAIL' | grep -v '=== '; running_lines; } | cut -c1-220 | sort -u)
fi
{
  echo ""
  echo "### Failures: $new NEW, $old known (#1479)"
  if [ $((new + old)) -eq 0 ]; then echo "_None in the logs._"; else printf '%s' "$body"; fi
  [ $new -gt 0 ] && echo "" && echo "NEW failures need a diagnosis, or an issue and a line in \`tools/ci/known_failures.txt\`."
} >> "$out"
echo "mark_failures: $new NEW, $old known"
# (#2219) for the `passed` job: a run whose only failures are known still covers its commit
[ -n "${GITHUB_OUTPUT:-}" ] && { echo "new=$new"; echo "known=$old"; } >> "$GITHUB_OUTPUT"
[ -z "$rcDir" ] && exit 0

# (#2120) The verdict, per failed scenario (the runner's "=== NAME FAIL" line), so a crash or a kill counts too.
bad=0; why=""
for f in "${files[@]}"; do
  log=$(tr -d '\r' < "$f")
  while IFS= read -r name; do
    [ -z "$name" ] && continue
    known=""
    while IFS= read -r l; do
      [ -z "$l" ] && continue
      known=$(knownIssue "$l"); [ -n "$known" ] && break
    done < <(grep -F -- "scenario: $name -> " <<< "$log" | grep -E -- '-> (FAIL|TIMEOUT|ERROR)')
    if [ -z "$known" ]; then bad=$((bad + 1)); why+="- \`$name\` ($(basename "$f"))"$'\n'; fi
  done < <(sed -nE 's/^scenario: === ([^ ]+) FAIL in .*/\1/p' <<< "$log" | sort -u)
done
while IFS= read -r l; do # (#2293) a scenario still RUNNING when the job ended counts like a failed one
  [ -z "$l" ] && continue
  [ -n "$(knownIssue "$l")" ] && continue
  bad=$((bad + 1)); why+="- \`$(cut -c1-120 <<< "$l")\`"$'\n'
done < <(running_lines)
for r in "$rcDir"/rc-*.txt; do
  [ -f "$r" ] || continue
  read -r logName rc planned < "$r" # (#2468) planned: how many scenarios the part was to run (absent: not known)
  [ "${rc:-0}" = 0 ] && continue
  if [ "$rc" = started ]; then # the step's own timeout ended it: the scenarios after the last one listed never ran
    bad=$((bad + 1)); why+="- \`$logName\`: the step did not finish (its timeout ended it)"$'\n'; continue
  fi
  if [[ "$logName" == join-logs/* ]]; then
    # (#2468) The server and join tests (step "Dedicated server and multiplayer"): the step only reports, like the scenario
    # steps. A FAIL line with no known line counts; a non-zero exit with no FAIL line at all means the run broke (a crash,
    # a timeout, a missing log). Exit non-zero with every FAIL line known (#1421's join lines) is not red.
    jl=$(tr -d '\r' < "$rcDir/$logName" 2>/dev/null | grep -E -- '-> FAIL' | grep -v '=== ')
    if [ -z "$jl" ]; then
      bad=$((bad + 1)); why+="- \`$logName\` exited $rc with no FAIL line listed (the server or join test broke)"$'\n'
    else
      while IFS= read -r l; do
        [ -n "$(knownIssue "$l")" ] && continue
        bad=$((bad + 1)); why+="- \`$(cut -c1-120 <<< "$l")\` ($logName)"$'\n'
      done <<< "$jl"
    fi
    continue
  fi
  if [ ! -f "$rcDir/$logName" ]; then
    # (#2468) The log is gone (the shared run folder was cleaned by another run, or the part never started): the exit code
    # alone says nothing about a scenario. The part's results.json files decide; none at all means the run broke.
    # Only this part's folder counts (scenarios-1.log -> scenarios/part1, scenarios-pose.log -> scenarios/pose...): another
    # part's passes say nothing about a part that never started. Every results.json in it must say PASS.
    part=${logName#scenarios-}; part=${part%.log}
    nres=0; nbad=0
    for d in "$rcDir/scenarios/part$part" "$rcDir/scenarios/$part"; do
      [ -d "$d" ] || continue
      while IFS= read -r rj; do
        nres=$((nres + 1)); grep -q '"verdict": "PASS"' "$rj" || nbad=$((nbad + 1))
      done < <(find "$d" -name results.json -type f 2>/dev/null)
      break
    done
    # a part that ran 3 of 40 scenarios (all PASS) and then lost its log is not green: all the planned ones must be there
    short=0; [[ "${planned:-}" =~ ^[0-9]+$ ]] && [ "$nres" -lt "$planned" ] && short=1
    if [ "$nres" -gt 0 ] && [ "$nbad" -eq 0 ] && [ $short -eq 0 ]; then
      echo "mark_failures: $logName is missing (exit $rc) but its $nres results.json files all say PASS: not counted"
    else
      bad=$((bad + 1)); why+="- \`$logName\` exited $rc and its log is missing ($nres results.json for its part, $nbad not PASS$([ $short -eq 1 ] && echo ", planned $planned"))"$'\n'
    fi
    continue
  fi
  if ! tr -d '\r' < "$rcDir/$logName" 2>/dev/null | grep -qE '^scenario: === [^ ]+ FAIL in '; then
    bad=$((bad + 1)); why+="- \`$logName\` exited $rc with no failed scenario listed (the run broke)"$'\n'
  fi
done
{
  echo ""
  if [ $bad -eq 0 ]; then echo "**Verdict (#2120): green** - every scenario failure is known."
  else echo "**Verdict (#2120): red** - $bad NEW:"; printf '%s' "$why"; fi
} >> "$out"
echo "mark_failures verdict: $bad NEW"
printf '%s' "$why" # (#2724) the reasons in the log too, not only in the job summary
[ $bad -eq 0 ]

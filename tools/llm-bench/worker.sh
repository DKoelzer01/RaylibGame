#!/bin/bash
# local_code worker (#2214): runs queued jobs from ~/llm/jobs one at a time with the benchmark's runner (our agent,
# ~20K-token budget), checks the guardrails and publishes the result for the session to review. Run from cron each
# minute (`* * * * * ~/llm/bench/worker.sh`); flock keeps one worker. Never pushes or merges anything.
#
# A job is ~/llm/jobs/<id>/job.json: {id, session, name, base (a branch or commit on GitHub), spec, files[], test_cmd}.
# The worker writes status.json ({state: queued|running|done|error, ...}) and result.json, and publishes
# ~/srv/raylibgame/local-code/<id>.{patch,bundle} (served at http://192.168.4.29:8787/local-code/).
set -uo pipefail
B=$HOME/llm/bench; J=$HOME/llm/jobs; PUB=$HOME/srv/raylibgame/local-code; URL=http://192.168.4.29:8787/local-code
MAX_LINES=300
mkdir -p "$J" "$PUB"
exec 8> "$J/worker.lock"; flock -n 8 || exit 0
status() { jq -n --arg s "$2" --arg m "${3:-}" '{state: $s, message: $m, at: (now|todate)}' > "$J/$1/status.json"; }

INVARIANTS='
Project invariants (a change that breaks one is rejected):
- Planet-scale positions stay double (DVec3, toLocalD/toWorldD, the body'"'"'s localModel); render-space floats are relative to world.renderOrigin.
- GL calls only on the main thread. The factory sim stays deterministic (integer math, fixed order).
- Match the surrounding style: comments say why, numbers carry units. No debug prints, no commented-out code, no unrelated changes.
- No save-format or network-protocol changes and no new public headers unless the spec lists them.
- Use the spec'"'"'s exact values, names, conditions and inputs. Never simplify, rename, reorder or replace them, even if
  you think another value is better: if the spec looks wrong, implement it as written and say so in the done summary.'

pending_in_batch() {  # another job of this batch still queued?
  local d
  for d in "$J"/*/; do
    [ -f "$d/job.json" ] && [ "$(jq -r '.batch // empty' "$d/job.json")" = "$1" ] &&
      [ "$(jq -r '.state // "queued"' "$d/status.json" 2>/dev/null || echo queued)" = queued ] && return 0
  done
  return 1
}
batch_check() {  # every passed chunk's test on the batch's combined result -> batches/<b>/check.json
  local b=$1 BD="$J/batches/$1" head cmds="" cid c kind tid="batch-$1" T="$B/tasks/batch-$1" row run
  head=$(cat "$BD/head")
  jq -n --arg h "$head" '{state: "running", head: $h, at: (now|todate)}' > "$BD/check.json"
  while read -r cid; do c=$(jq -r .test_cmd "$J/$cid/job.json"); cmds="${cmds:+$cmds && }( $c )"; done < "$BD/chunks"
  if echo "$cmds" | grep -q 'TESTS' && echo "$cmds" | grep -q -- '--scenario'; then kind=mixed
  elif echo "$cmds" | grep -q 'TESTS'; then kind=unit
  elif echo "$cmds" | grep -q -- '--scenario'; then kind=scenario
  elif echo "$cmds" | grep -q 'GAME'; then kind=game
  else kind=plain; fi
  rm -rf "$T"; mkdir -p "$T"; : > "$T/test.patch"; : > "$T/ref.patch"; echo "batch check" > "$T/spec.md"
  jq -n --arg id "$tid" --arg h "$head" --arg k "$kind" --arg c "$cmds" \
    '{id: $id, base: $h, kind: $k, difficulty: "batch", subject: "batch check", files: [], test_cmd: $c, ref_lines_changed: null}' > "$T/task.json"
  timeout 3600 "$B/run.sh" "$tid" check > "$BD/check.log" 2>&1
  row=$(grep -E '^\{"time"' "$BD/check.log" | tail -1); run=$(echo "$row" | jq -r '.run // empty')
  jq -n --arg h "$head" --argjson row "${row:-null}" --rawfile chunks "$BD/chunks" \
     --arg tail "$( [ -n "$run" ] && { tail -20 "$B/runs/$run/test-last.log"; grep -E 'error' "$B/runs/$run/build-last.log" | head -8; } )" \
     '{state: "done", head: $h, pass: ($row.pass // false), chunks: ($chunks | split("\n") | map(select(. != ""))),
       output_tail: $tail, at: (now|todate)}' > "$BD/check.json"
}

for jd in $(ls -d "$J"/*/ 2>/dev/null | sort); do
  id=$(basename "$jd"); [ -f "$jd/job.json" ] || continue
  st=$(jq -r '.state // "queued"' "$jd/status.json" 2>/dev/null || echo queued)
  [ "$st" = queued ] || continue
  status "$id" running "started"
  job="$jd/job.json"; tid="job-$id"; T="$B/tasks/$tid"; rm -rf "$T"; mkdir -p "$T"
  base_ref=$(jq -r .base "$job")
  # a branch or a commit on GitHub (GitHub serves any commit by its hash). (#2214) The commit is pinned in job.json
  # (base_sha) the first time, by the MCP at submission or here, so a re-run uses the same base, not a moved branch tip.
  sha=$(jq -r '.base_sha // empty' "$job")
  if [ -n "$sha" ]; then git -C "$B/repo" cat-file -e "$sha^{commit}" 2>/dev/null || git -C "$B/repo" fetch -q origin "$sha" 2>/dev/null
  elif git -C "$B/repo" fetch -q origin "$base_ref" 2>/dev/null; then sha=$(git -C "$B/repo" rev-parse FETCH_HEAD)
  else sha=$(git -C "$B/repo" rev-parse --verify -q "$base_ref^{commit}" 2>/dev/null); fi
  [ -n "$sha" ] && ! jq -e '.base_sha' "$job" >/dev/null 2>&1 && jq --arg s "$sha" '. + {base_sha: $s}' "$job" > "$job.tmp" && mv "$job.tmp" "$job"
  if [ -z "$sha" ]; then status "$id" error "base $base_ref not found on GitHub (push the branch first)"; continue; fi
  # (#2214) a batch: each chunk runs on top of the chunks of its batch that passed so far (one job at a time anyway),
  # so chunks never conflict; one that fails is left out of the batch's result
  batch=$(jq -r '.batch // empty' "$job"); BD=""
  if [ -n "$batch" ]; then
    BD="$J/batches/$batch"; mkdir -p "$BD"
    [ -s "$BD/base" ] || echo "$sha" > "$BD/base"
    [ -s "$BD/head" ] || echo "$sha" > "$BD/head"
    sha=$(cat "$BD/head")
    git -C "$B/repo" cat-file -e "$sha^{commit}" 2>/dev/null || { status "$id" error "the batch's head $sha is missing"; continue; }
  fi
  # unit: runs $TESTS; scenario: runs $GAME --scenario (the verdict is read from results.json); game: other $GAME runs;
  # plain: anything else (scripts, static checks), no game build
  tc=$(jq -r .test_cmd "$job")
  if echo "$tc" | grep -q 'TESTS'; then kind=unit
  elif echo "$tc" | grep -q -- '--scenario'; then kind=scenario
  elif echo "$tc" | grep -q 'GAME'; then kind=game
  else kind=plain; fi
  jq --arg sha "$sha" --arg kind "$kind" '{id: ("job-" + .id), base: $sha, kind: $kind, difficulty: "job", subject: .name,
      files: .files, test_cmd: .test_cmd, ref_lines_changed: null}' "$job" > "$T/task.json"
  { jq -r .spec "$job"; echo "$INVARIANTS"; } > "$T/spec.md"
  : > "$T/test.patch"; : > "$T/ref.patch"
  CTX_CHARS=80000 timeout 3600 "$B/run.sh" "$tid" job > "$jd/run.log" 2>&1
  row=$(grep -E '^\{"time"' "$jd/run.log" | tail -1)
  run=$(echo "$row" | jq -r '.run // empty')
  if [ -z "$run" ]; then status "$id" error "the runner failed: $(tail -3 "$jd/run.log" | tr '\n' ' ')"; continue; fi
  R="$B/runs/$run"
  # the change as one commit on the base: a bundle the session fetches (line endings follow its checkout) + a .patch
  W="$B/jobwork"; [ -d "$W/.git" ] || git clone -q "$B/repo" "$W"
  git -C "$W" fetch -q "$B/repo" "$sha" && git -C "$W" checkout -q -f --detach "$sha" && git -C "$W" clean -qfdx
  bundle=""
  if [ -s "$R/model.diff" ] && git -C "$W" apply --whitespace=nowarn "$R/model.diff"; then
    git -C "$W" add -A
    git -C "$W" -c user.name="local model" -c user.email=local-model@deweyserver commit -qm "local_code $id: $(jq -r .name "$job")"
    git -C "$W" branch -f "local-$id" HEAD
    git -C "$W" bundle create -q "$PUB/$id.bundle" "local-$id" "^$sha" && bundle="$URL/$id.bundle"
  fi
  cp "$R/model.diff" "$PUB/$id.patch" 2>/dev/null
  # guardrails and the status (tests_pass / tests_fail / build_fail / out_of_scope / too_large / no_change)
  scope=$(echo "$row" | jq -r .scope_violations); lines=$(echo "$row" | jq -r .lines_changed)
  if [ "$lines" = 0 ]; then s=no_change
  elif [ -n "$scope" ]; then s=out_of_scope
  elif [ "$lines" -gt $MAX_LINES ]; then s=too_large
  elif [ "$(echo "$row" | jq -r .pass)" = true ]; then s=tests_pass
  elif grep -q build_failed "$R/rounds.tsv" && [ "$(tail -1 "$R/rounds.tsv" | cut -f5)" = build_failed ]; then s=build_fail
  else s=tests_fail; fi
  # a passing batch chunk becomes the batch's new head; the batch bundle holds one commit per passed chunk
  if [ -n "$BD" ] && [ "$s" = tests_pass ] && [ -n "$bundle" ]; then
    new=$(git -C "$W" rev-parse "local-$id")
    git -C "$B/repo" fetch -q "$W" "local-$id"   # the next chunk's checkout needs these objects
    echo "$new" > "$BD/head"; echo "$id" >> "$BD/chunks"
    git -C "$W" branch -f "batch-$batch" "$new"
    git -C "$W" bundle create -q "$PUB/batch-$batch.bundle" "batch-$batch" "^$(cat "$BD/base")"
    rm -f "$BD/check.json"   # the batch changed: its combined check is due again
  elif [ -n "$BD" ]; then echo "$id $s" >> "$BD/left_out"; fi
  test_tail=$(tail -25 "$R/test-last.log" 2>/dev/null; grep -E 'error' "$R/build-last.log" 2>/dev/null | head -10)
  jq -n --arg id "$id" --arg s "$s" --argjson row "$row" --arg base "$sha" --arg bundle "$bundle" --arg patch "$URL/$id.patch" \
     --arg batch "$batch" \
     --rawfile diff <(head -250 "$R/model.diff") --arg tail "$test_tail" --rawfile agent <(cat "$R/agent.json" 2>/dev/null || echo '{}') \
     '{id: $id, status: $s, base: $base, rounds: $row.rounds, steps: $row.steps, wall_s: $row.wall_s,
       lines_changed: $row.lines_changed, out_of_scope: $row.scope_violations, new_warnings: $row.new_warnings,
       debug_lines: $row.debug_lines, summary: (($agent | fromjson? // {}) .summary // ""),
       diff: $diff, test_output_tail: $tail, patch_url: $patch, bundle_url: $bundle,
       apply: (if $bundle == "" then "" else "mkdir -p build && C:/Windows/System32/OpenSSH/scp.exe -q -o BatchMode=yes deweyserver:srv/raylibgame/local-code/\($id).bundle build/\($id).bundle && git fetch -q build/\($id).bundle local-\($id) && git cherry-pick -n FETCH_HEAD" end),
       apply_http: (if $bundle == "" then "" else "curl -s -o build/\($id).bundle \($bundle) && git fetch -q build/\($id).bundle local-\($id) && git cherry-pick -n FETCH_HEAD" end),
       batch: (if $batch == "" then null else {name: $batch, in_batch_result: ($s == "tests_pass"),
         status_tool: "local_code_batch(\"\($batch)\")"} end),
       note: "Review the diff against the spec before applying (passing tests do not prove the change correct)."}' > "$jd/result.json"
  status "$id" done "$s"
  # the batch's queue is empty: check every passed chunk's test on the combined result
  if [ -n "$BD" ] && [ -s "$BD/chunks" ] && ! pending_in_batch "$batch"; then batch_check "$batch"; fi
done

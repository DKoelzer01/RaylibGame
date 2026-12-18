#!/bin/bash
# code_worker (#2214): runs queued jobs from ~/llm/jobs one at a time with the benchmark's runner (our agent,
# ~20K-token budget), checks the guardrails and publishes the result for the session to review. Run from cron each
# minute (`* * * * * ~/llm/bench/worker.sh`); flock keeps one worker. Never pushes or merges anything.
#
# A job is ~/llm/jobs/<id>/job.json: {id, session, name, base (a branch or commit on GitHub), spec, files[], test_cmd}.
# The worker writes status.json ({state: queued|running|done|error, ...}) and result.json, and publishes
# ~/srv/raylibgame/code-worker/<id>.{patch,bundle} (served at http://192.168.4.29:8787/code-worker/).
set -uo pipefail
B=$HOME/llm/bench; J=$HOME/llm/jobs; PUB=$HOME/srv/raylibgame/code-worker; URL=http://192.168.4.29:8787/code-worker
MAX_LINES=300
mkdir -p "$J" "$PUB"
# (#2214, #2940) LANES lanes (default 4), one job each at a time (the model server has one slot per lane): cron starts a
# worker every minute and it takes the first free lane. Lane 1 keeps the original lock and folders; lane N has its own (suffix -N).
LANE=""
for l in $(seq 1 "${LANES:-4}"); do
  exec 8> "$J/worker$( [ $l = 1 ] || echo "-$l" ).lock"
  if flock -n 8; then LANE=$l; break; fi
  exec 8>&-
done
[ -n "$LANE" ] || exit 0
SUF=$( [ "$LANE" = 1 ] || echo "-$LANE" ); export LANE
status() { jq -n --arg s "$2" --arg m "${3:-}" '{state: $s, message: $m, at: (now|todate)}' > "$J/$1/status.json"; }

# (#2690) a CI regression shard is running on this host: it gets the CPU (its multiplayer timing tests failed under load
# on 11-30). Start no job and no pre-warm build until it ends; cron retries every minute, a running job finishes.
if pgrep -f 'regression\.sh .*--shard' > /dev/null; then
  for d in "$J"/*/; do
    [ -f "$d/job.json" ] && [ "$(jq -r '.state // "queued"' "$d/status.json" 2>/dev/null)" = queued ] &&
      status "$(basename "$d")" queued "waiting: a CI regression shard is running on deweyserver (#2690)"
  done
  exit 0
fi

# (#2929) local mode: the local chat model has both GPUs (~/llm/local-mode.sh on). Start no job until it is off.
if [ -f "$HOME/llm/LOCAL_MODE" ]; then
  for d in "$J"/*/; do
    [ -f "$d/job.json" ] && [ "$(jq -r '.state // "queued"' "$d/status.json" 2>/dev/null)" = queued ] &&
      status "$(basename "$d")" queued "waiting: local mode is on (#2929)"
  done
  exit 0
fi

# (#2971) the rules every job runs under live in worker-rules.md (section 1, between the markers), read from
# origin/staging for each job so a merged change applies to the next job; the deployed copy next to this script is
# the fallback (before the file is on staging, or when the fetch fails)
model_rules() {
  git -C "$B/repo" fetch -q --no-write-fetch-head origin "+refs/heads/staging:refs/remotes/origin/staging" 2>/dev/null
  local r
  r=$(git -C "$B/repo" show refs/remotes/origin/staging:tools/llm-bench/worker-rules.md 2>/dev/null || cat "$B/worker-rules.md" 2>/dev/null)
  printf '%s\n' "$r" | tr -d '\r' | sed -n '/<!-- model-rules:start -->/,/<!-- model-rules:end -->/p' | sed '1d;$d'
}

# (#3943) true when every editable file of the job is under docs/ (empty list: no): such a job gets no rules block.
docs_only() {  # <job.json>
  local f
  f=$(jq -r '.files[]' "$1" 2>/dev/null)
  [ -n "$f" ] && ! echo "$f" | grep -qvE '^docs/'
}

job_kind() {  # <test_cmd>: build KIND for a job (#4612); mixed when it runs both $TESTS and a scenario (as batch_check
  # always did: a mixed command needs the game binary too), else unit / scenario / game / plain
  local tc=$1
  if echo "$tc" | grep -q 'TESTS' && echo "$tc" | grep -q -- '--scenario'; then echo mixed
  elif echo "$tc" | grep -q 'TESTS'; then echo unit
  elif echo "$tc" | grep -q -- '--scenario'; then echo scenario
  elif echo "$tc" | grep -q 'GAME'; then echo game
  else echo plain; fi
}

WARM_REFS="staging ladder"   # the shared branches with their own build folder (out-<ref>), kept warm while idle
build_key() {  # <base ref> <sha>: a shared branch's name, else the shared branch the commit is fewest commits ahead of
  local r best="" n bestn=
  for r in $WARM_REFS; do [ "$1" = "$r" ] && { echo "$r"; return; }; done
  for r in $WARM_REFS; do
    n=$(git -C "$B/repo" rev-list --count "refs/remotes/origin/$r..$2" 2>/dev/null) || continue
    if [ -z "$bestn" ] || [ "$n" -lt "$bestn" ]; then best=$r; bestn=$n; fi
  done
  echo "${best:-other}"
}
prewarm() {  # one shared branch whose tip moved: build it (game + game_tests) at low priority, so jobs start warm
  local r tip T
  for r in $WARM_REFS; do
    git -C "$B/repo" fetch -q --no-write-fetch-head origin "+refs/heads/$r:refs/remotes/origin/$r" 2>/dev/null || continue
    tip=$(git -C "$B/repo" rev-parse "refs/remotes/origin/$r")
    [ "$(cat "$B/warm-$r$SUF" 2>/dev/null)" = "$tip" ] && continue
    T="$B/tasks/warm-$r$SUF"; rm -rf "$T"; mkdir -p "$T"; : > "$T/test.patch"; : > "$T/ref.patch"; echo warm > "$T/spec.md"
    jq -n --arg id "warm-$r$SUF" --arg h "$tip" \
      '{id: $id, base: $h, kind: "warm", difficulty: "warm", subject: "pre-warm", files: [], test_cmd: "true", ref_lines_changed: null}' > "$T/task.json"
    BUILD_KEY=$r CPU_SHARES=256 timeout 3600 "$B/run.sh" "warm-$r$SUF" check > "$B/warm-$r$SUF.log" 2>&1 && echo "$tip" > "$B/warm-$r$SUF"
    return   # one per minute: a job queued meanwhile waits for at most one warm build
  done
}
any_queued() {
  local d
  for d in "$J"/*/; do
    [ -f "$d/job.json" ] && [ "$(jq -r '.state // "queued"' "$d/status.json" 2>/dev/null || echo queued)" = queued ] && return 0
  done
  return 1
}
pending_in_batch() {  # another job of this batch still queued or running (on the other lane)?
  local d s
  for d in "$J"/*/; do
    [ -f "$d/job.json" ] && [ "$(jq -r '.batch // empty' "$d/job.json")" = "$1" ] || continue
    s=$(jq -r '.state // "queued"' "$d/status.json" 2>/dev/null || echo queued)
    [ "$s" = queued ] || [ "$s" = running ] && return 0
  done
  return 1
}
batch_running() {  # a chunk of this batch running now: the next chunk must wait for its result
  local d
  for d in "$J"/*/; do
    [ -f "$d/job.json" ] && [ "$(jq -r '.batch // empty' "$d/job.json")" = "$1" ] &&
      [ "$(jq -r '.state // empty' "$d/status.json" 2>/dev/null)" = running ] && return 0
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
  BUILD_KEY=$(cat "$BD/key" 2>/dev/null || echo other) timeout 3600 "$B/run.sh" "$tid" check > "$BD/check.log" 2>&1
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
  # chunks of one batch run one after another, each on the previous one's result: skip while one of them runs
  # (the check and the claim under one lock, so the two lanes can't start two chunks of a batch at once)
  exec 9> "$J/claim.lock"; flock 9
  b=$(jq -r '.batch // empty' "$jd/job.json")
  if { [ -n "$b" ] && batch_running "$b"; } || ! mkdir "$jd/.claim" 2>/dev/null; then flock -u 9; continue; fi
  status "$id" running "started (lane $LANE)"; flock -u 9
  job="$jd/job.json"; tid="job-$id"; T="$B/tasks/$tid"
  # (#4061) keep each attempt's spec.md and task.json in the job folder: $T is recreated on every run
  if [ -f "$T/spec.md" ]; then n=$(( $(ls -d "$jd/attempts"/*/ 2>/dev/null | wc -l) + 1 )); mkdir -p "$jd/attempts/$n"; cp "$T/spec.md" "$jd/attempts/$n/spec.md"; [ -f "$T/task.json" ] && cp "$T/task.json" "$jd/attempts/$n/task.json"; fi
  rm -rf "$T"; mkdir -p "$T"
  base_ref=$(jq -r .base "$job")
  # a branch or a commit on GitHub (GitHub serves any commit by its hash). (#2214) The commit is pinned in job.json
  # (base_sha) the first time, by the MCP at submission or here, so a re-run uses the same base, not a moved branch tip.
  sha=$(jq -r '.base_sha // empty' "$job")
  # (a lane's own ref, not FETCH_HEAD: the two lanes share this repo)
  if [ -n "$sha" ]; then git -C "$B/repo" cat-file -e "$sha^{commit}" 2>/dev/null || git -C "$B/repo" fetch -q --no-write-fetch-head origin "$sha" 2>/dev/null
  elif git -C "$B/repo" fetch -q --no-write-fetch-head origin "+$base_ref:refs/worker/lane$LANE" 2>/dev/null; then sha=$(git -C "$B/repo" rev-parse "refs/worker/lane$LANE")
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
  # (#2618) a chunk that needs one this batch left out can't work: it shares a file with that chunk or names one of its
  # files in its spec. It ends at once as `skipped` instead of spending its 60 steps on code that isn't there (spell-b:
  # spellgraph ran without spelltokens). Skipped chunks join left_out, so a chain of dependents stops too.
  dep=""
  if [ -n "$BD" ] && [ -s "$BD/left_out" ]; then
    while read -r fid _; do
      while read -r f; do
        if jq -e --arg f "$f" '.files | index($f)' "$job" >/dev/null || jq -r .spec "$job" | grep -qF -- "$(basename "$f")"; then dep=$fid; break 2; fi
      done < <(jq -r '.files[]' "$J/$fid/job.json")
    done < "$BD/left_out"
  fi
  if [ -n "$dep" ]; then
    jq -n --arg id "$id" --arg dep "$dep" --arg dname "$(jq -r .name "$J/$dep/job.json")" --arg dst "$(jq -r '.status // "?"' "$J/$dep/result.json" 2>/dev/null)" \
       --arg batch "$batch" --arg base "$sha" \
       '{id: $id, status: "skipped", base: $base, rounds: 0, steps: 0, wall_s: 0, lines_changed: 0, depends_on: $dep,
         summary: "skipped: depends on \($dname) (\($dep), \($dst)), which this batch left out",
         diff: "", batch: {name: $batch, in_batch_result: false, status_tool: "code_worker_batch(\"\($batch)\")"},
         note: "Fix or split the chunk it depends on, then resubmit both under a NEW batch name (in this one they would be skipped again)."}' > "$jd/result.json"
    echo "$id skipped" >> "$BD/left_out"; status "$id" done skipped
    if [ -s "$BD/chunks" ] && ! pending_in_batch "$batch"; then batch_check "$batch"; fi
    continue
  fi
  # the build folder: the batch's, or the shared branch this base is closest to
  key=$( [ -n "$BD" ] && cat "$BD/key" 2>/dev/null ); [ -n "$key" ] || key=$(build_key "$base_ref" "$sha")
  [ -n "$BD" ] && echo "$key" > "$BD/key"
  # unit: runs $TESTS; scenario: runs $GAME --scenario (the verdict is read from results.json); game: other $GAME runs;
  # plain: anything else (scripts, static checks), no game build; mixed: $TESTS and --scenario in one command (#4612)
  tc=$(jq -r .test_cmd "$job")
  kind=$(job_kind "$tc")
  jq --arg sha "$sha" --arg kind "$kind" '{id: ("job-" + .id), base: $sha, kind: $kind, difficulty: "job", subject: .name,
      files: .files, test_cmd: .test_cmd, ref_lines_changed: null}' "$job" > "$T/task.json"
  if docs_only "$job"; then
    jq -r .spec "$job" > "$T/spec.md"   # (#3943) docs-only job: no rules block in the prompt
  else
    # (#4061) model_rules strips the marker lines; re-wrap the block so mini_agent's rules_block() can find it for the invariants hash
    { jq -r .spec "$job"; echo; echo '<!-- model-rules:start -->'; model_rules; echo '<!-- model-rules:end -->'; } > "$T/spec.md"
  fi
  : > "$T/test.patch"; : > "$T/ref.patch"
  mf=$( [ "$(jq -r '.must_fail // false' "$job")" = true ] && echo 1 || echo 0 )
  MUST_FAIL=$mf BUILD_KEY=$key CTX_CHARS=80000 timeout 3600 "$B/run.sh" "$tid" job > "$jd/run.log" 2>&1
  row=$(grep -E '^\{"time"' "$jd/run.log" | tail -1)
  run=$(echo "$row" | jq -r '.run // empty')
  if [ -z "$run" ]; then status "$id" error "the runner failed: $(tail -3 "$jd/run.log" | tr '\n' ' ')"; continue; fi
  R="$B/runs/$run"
  # the change as one commit on the base: a bundle the session fetches (line endings follow its checkout) + a .patch
  W="$B/jobwork$SUF"; [ -d "$W/.git" ] || git clone -q "$B/repo" "$W"
  git -C "$W" fetch -q "$B/repo" "$sha" && git -C "$W" checkout -q -f --detach "$sha" && git -C "$W" clean -qfdx
  bundle=""
  if [ -s "$R/model.diff" ] && git -C "$W" apply --whitespace=nowarn "$R/model.diff"; then
    git -C "$W" add -A
    git -C "$W" -c user.name="code worker" -c user.email=code-worker@deweyserver commit -qm "code_worker $id: $(jq -r .name "$job")"
    git -C "$W" branch -f "job-$id" HEAD
    git -C "$W" bundle create -q "$PUB/$id.bundle" "job-$id" "^$sha" && bundle="$URL/$id.bundle"
  fi
  cp "$R/model.diff" "$PUB/$id.patch" 2>/dev/null
  # guardrails and the status (tests_pass / tests_fail / build_fail / out_of_scope / too_large / no_change / tests_missing)
  scope=$(echo "$row" | jq -r .scope_violations); lines=$(echo "$row" | jq -r .lines_changed)
  if [ "$lines" = 0 ]; then s=no_change
  elif [ -n "$scope" ]; then s=out_of_scope
  elif [ "$lines" -gt $MAX_LINES ]; then s=too_large
  # must_fail_on_base: a test that passes without the fix is not a pass. A diff with no test hunks (exit 12) is a pass
  # (#2777): the test was already in base, which test_cmd ran; `no_test_found` read as a failure and left correct
  # chunks out of their batch (fails_on_base says it was not checked)
  elif [ "$mf" = 1 ] && [ "$(echo "$row" | jq -r .pass)" = true ] && [ "$(echo "$row" | jq -r .basefail_exit)" = 11 ]; then s=test_passes_on_base
  elif [ "$(echo "$row" | jq -r .pass)" = true ] && [ "$(jq -r '(.missing_tests // []) | length' "$R/agent.json" 2>/dev/null)" != 0 ]; then s=tests_missing
  elif [ "$(echo "$row" | jq -r .pass)" = true ]; then s=tests_pass
  elif grep -q build_failed "$R/rounds.tsv" && [ "$(tail -1 "$R/rounds.tsv" | cut -f5)" = build_failed ]; then s=build_fail
  else s=tests_fail; fi
  # a passing batch chunk becomes the batch's new head; the batch bundle holds one commit per passed chunk
  if [ -n "$BD" ] && [ "$s" = tests_pass ] && [ -n "$bundle" ]; then
    new=$(git -C "$W" rev-parse "job-$id")
    git -C "$B/repo" fetch -q --no-write-fetch-head "$W" "job-$id"   # the next chunk's checkout needs these objects
    echo "$new" > "$BD/head"; echo "$id" >> "$BD/chunks"
    git -C "$W" branch -f "batch-$batch" "$new"
    git -C "$W" bundle create -q "$PUB/batch-$batch.bundle" "batch-$batch" "^$(cat "$BD/base")"
    rm -f "$BD/check.json"   # the batch changed: its combined check is due again
  elif [ -n "$BD" ]; then echo "$id $s" >> "$BD/left_out"; fi
  # (#4061) the commit this job produced and whether it landed, so a dataset builder need not match patch-ids
  commit=""; landed=""
  [ -n "$bundle" ] && commit=$(git -C "$W" rev-parse "job-$id" 2>/dev/null || true)
  if [ -n "$BD" ]; then if [ "$s" = tests_pass ] && [ -n "$bundle" ]; then landed=true; echo "$id $commit" >> "$BD/landed"; else landed=false; fi; fi
  test_tail=$(tail -25 "$R/test-last.log" 2>/dev/null; grep -E 'error' "$R/build-last.log" 2>/dev/null | head -10)
  jq -n --arg id "$id" --arg s "$s" --argjson row "$row" --arg base "$sha" --arg bundle "$bundle" --arg patch "$URL/$id.patch" --arg commit "$commit" --arg landed "$landed" \
     --arg batch "$batch" \
     --rawfile diff <(head -250 "$R/model.diff") --arg tail "$test_tail" --rawfile agent <(cat "$R/agent.json" 2>/dev/null || echo '{}') \
     '{id: $id, status: $s, base: $base, commit: (if $commit == "" then null else $commit end),
       landed: (if $landed == "" then null else ($landed == "true") end),
       rounds: $row.rounds, steps: $row.steps, wall_s: $row.wall_s,
       lines_changed: $row.lines_changed, out_of_scope: $row.scope_violations, new_warnings: $row.new_warnings,
       debug_lines: $row.debug_lines,
       fails_on_base: ({"0": "yes: the new tests fail without the fix", "10": "build only: the tests need code the fix adds (check they assert the behaviour)",
                        "11": "NO: the new tests pass without the fix", "12": "not checked: the diff adds no test (the test was already in base; check it fails there yourself)", "13": "check could not run"}[$row.basefail_exit // ""] // null),
       # (#2777) an empty summary on a failure told the caller nothing: say where the agent stopped
       summary: (($agent | fromjson? // {}) as $a | if ($a.summary // "") != "" then $a.summary
                 else "agent stopped (\($a.stop // "unknown")) after \($a.steps // 0) steps, \($a.edits // 0) edits, \($a.tests // 0) test runs" end),
       diff: $diff, test_output_tail: $tail, patch_url: $patch, bundle_url: $bundle,
       apply: (if $bundle == "" then "" else "mkdir -p build && C:/Windows/System32/OpenSSH/scp.exe -q -o BatchMode=yes deweyserver:srv/raylibgame/code-worker/\($id).bundle build/\($id).bundle && git fetch -q build/\($id).bundle job-\($id) && git cherry-pick -n FETCH_HEAD" end),
       apply_http: (if $bundle == "" then "" else "curl -s -o build/\($id).bundle \($bundle) && git fetch -q build/\($id).bundle job-\($id) && git cherry-pick -n FETCH_HEAD" end),
       batch: (if $batch == "" then null else {name: $batch, in_batch_result: ($s == "tests_pass"),
         status_tool: "code_worker_batch(\"\($batch)\")"} end),
       note: "Review the diff against the spec before applying (passing tests do not prove the change correct).",
       # (#2777) one concrete next step per outcome: callers gave up on the tool after a bare `no_change` or `build_fail`
       next: ({
         tests_pass: "Review the diff; apply it (apply) or the whole batch (code_worker_batch).",
         tests_fail: "Read test_output_tail. Usually the spec left a behaviour open: pin it (exact values, the assert it must meet) and resubmit; or apply the diff and fix the rest yourself.",
         build_fail: "Read test_output_tail: most build failures are a guessed name, field or type. Paste the exact declarations it needs into the spec (code_body(name) gives one) and resubmit.",
         no_change: "The worker made no edit (it ran out of steps exploring). Cut the spec to one function or file, under ~4,000 characters, with the declarations pasted in; resubmit.",
         too_large: "Over the size limit, nothing applied: split it into chunks of 50-150 lines in one batch and resubmit.",
         out_of_scope: "It edited files outside `files`: add the file if it really needs it, or say in the spec what not to touch; resubmit.",
         test_passes_on_base: "The change works, but its test also passes without it: tighten the test (assert what the fix changes) or resubmit without must_fail_on_base.",
         tests_missing: "The test command passes but the change lacks tests the spec asks for (result: missing_tests in the run'"'"'s agent.json). Name each test in the spec with what it asserts, set must_fail_on_base, and resubmit.",
         skipped: "It depends on a chunk this batch left out (summary names it): fix or split that chunk, then resubmit both under a NEW batch name."
       }[$s] // "")}' > "$jd/result.json"
  status "$id" done "$s"
  # (#2810) the job's run to Langfuse (session = the submitting session), in the background
  ( timeout 120 python3 "$B/bin/lf_upload.py" "$R" >> "$B/lf_upload.log" 2>&1 & )
  # the batch's queue is empty: check every passed chunk's test on the combined result
  if [ -n "$BD" ] && [ -s "$BD/chunks" ] && ! pending_in_batch "$batch"; then batch_check "$batch"; fi
done
# idle: build a shared branch whose tip moved, so the next job on it starts warm
any_queued || prewarm

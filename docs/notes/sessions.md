# Sessions, coordination and local mode

Moved from CLAUDE.md (#3584) so it is not read on every call. The core rules (thresholds, one task per subagent, waits, refusals) stay in CLAUDE.md.

## Local mode (claude-local, `CLAUDE_LOCAL=1`, #2929)

**Local mode (claude-local, `CLAUDE_LOCAL=1`, #2929):** a session the user runs on the local model skips the code_worker
rule (code_worker is paused in local mode: edit files directly), the machine slot and the stop guard (their hooks let it
through). Every other rule here applies. A local model knows less and guesses more, so in local mode also:
- Start from current code: `git fetch` and check how far the checkout is behind `origin/staging` before reviewing or
  changing anything; say so if it is behind.
- Look facts up, never recall them: every issue or PR number through `gh issue view`/`issue_search` before you cite it;
  every file, function, hook or setting read before you describe, change or duplicate it (code_find/code_grep, Read).
- Check what exists before proposing something new: a hook, script or rule that already does the job is extended, not copied.
- Propose before changing hooks, settings, CLAUDE.md, CI or anything on deweyserver: show the diff and wait for the
  user's yes. Small, reversible steps; no deletes, force-pushes, merges, or service restarts unless the user asks.
- Say how sure you are and what you did not check. "I don't know" beats a guess.
- Check behaviour against evidence, not only code: logs (`%TEMP%\stop-guard.log`), transcripts, a test run, or the tool's
  docs for runtime behaviour (what a hook's "block" does). Mark each claim as seen or inferred.
- Before loosening a guard, hook or rule, find why it exists (`git log -S`, its issue, `docs/notes/incidents.md`) and say
  why the change does not reopen that problem.

## How work runs

- **How work runs now (user, 2026-12-08, #3224):** the user -> duet (the user's Claude chat; optional) -> the
  coordinators -> one-off Sonnet topic subagents -> delegates (local model, write specs) -> code_worker (local model,
  writes code and tests). The old permanent topic sessions are archived; the areas named below are still the ownership
  map. `docs/queues/` (retired 2026-12-08) and the stop guard (off since 2026-12-04) no longer describe how work runs;
  what is next comes from `docs/project/roadmap.md`.
  - **Two coordinators:** **Pilot 2** (merges, promotion staging -> develop -> main, the board, everything not listed
    next) and **RaylibGame Local Work** (the AI/ML stream: the model runtime #3104, #3105, training data, the creature
    and humanoid minds, the Qwen4 serving stack). Each sets board Status only on its own issues. Either announces a
    restart or config change of the Qwen4 servers (llm-small, this PC's :8096) to the other first and waits for its go.

## Coordinator lanes (user, 2026-12-11; server side live since the 08:00 UTC MCP restart)

- **Shape:** one **planner** (Opus, lane `planner`): plans across workstreams, splits work into tasks, does the hard
  reviews (architecture, risky diffs, escalations), and is mostly idle. **Topic lanes** (Sonnet), each in one fixed
  lane: `coordinator-5`..`coordinator-22` by topic (lanes.json), plus `coordinator-3` (ML training); `coordinator-1`, `-2`
  and `-4` are retired (roster: `docs/rules/limits.json`). Everything below them (subagents, delegates, code_worker, CI, the ledger, the wake
  service) is unchanged. The lane is the identity: wakes, the planner and the queue page address the lane, and the
  server resolves it to the session that joined it last.
- **Start and after any compaction or `/clear`:** headless lane sessions start with `claude --autocompact 200000` and
  compact in place (no restart, no handoff file); interactive or tmux sessions (the Planner, Infra) restart at 250K. Not 120000: a
  compacted session reloads about 87K tokens (CLAUDE.md, hook outputs, tools), and the trigger is the setting minus a
  reserve, so 120000 compacts again on the first turn and Claude Code stops it as "thrashing" (miplands, 2026-12-11). The first call, and
  again after every compaction or rename: `lane_join(lane="coordinator-N", name="<name others message>")`. Its result
  (the lane's tasks with their links) is the session's whole state.
- **Taking work:** `task_next(lane)`. The order is: the highest-priority queued task in the lane, then (if the lane
  auto-pulls and is under its cap, default 3) a free open issue labelled `lane-ready`, preferring the lane's areas. On
  `{"none": ...}`: once, `lane_task_add(lane="planner", title="<lane> needs work: <one line>")`, then idle. Don't poll:
  a task queued in your lane wakes you. One issue is active in one lane at a time; a finished issue is not pulled again
  for 14 days.
- **`lane-ready` is the user's gate.** It is NOT the PR label `ready` (the merge bot's merge gate). Only the user or
  the planner labels issues `lane-ready`. These are never pulled: `needs decision`, `needs repro`, `needs playtest`,
  `deferred`, `fixed in open PR`, `tracking`. The issue index refreshes every 15 min.
- **Requested or autonomous (user, 2026-12-13, for the spend split):** every lane task records whether the user asked
  for it, in its links: `links={"requested_by_user": true, "ask": "<card / board id / issue comment / short quote>"}`
  when it comes from a user card, ruling or the user's own words (also when a session relays them), else
  `{"requested_by_user": false}`. A follow-up a task spawns on its own (fix-ups, merge joins, conflict and CI repairs,
  knowledge-card upkeep, auto-pulled issues) is `false` unless the user asked for it. Steps of an epic the user asked for
  are `true`. The server joins pipeline turns to their task to split Claude spend into requested and autonomous.
- **Task state:** `lane_task_update(id, state, note="<one line>", links={...})`. States are queued, in_progress,
  review (applied or PR open, waiting on CI or the merge bot), blocked (the note says why), done, dropped. Link every
  delegate, batch, job and PR as you create it (`links={"delegates": [...], "batches": [...], "jobs": [...], "pr": N}`):
  the queue page shows their live status, so progress needs no messages.
- **Epics (user, 2026-12-12, #3899):** a multi-day job is an epic, not a task left in progress across its steps.
  `lane_task_add(..., kind="epic")` (or `lane_task_update(id, kind="epic")`) puts it in state `tracking`, outside the
  cap; each step is `lane_task_add(..., parent=<epic id>)`, an ordinary task that counts. Keep at most 4 steps in
  progress per lane. `task_board` lists each epic with its steps and marks it STALE after 48 h with no step in progress
  or review; `task_next` returns `stale_epics`: start its next step, or set the epic done or dropped. One open task per
  issue: if the epic holds the issue, its steps go without one or with their own sub-issues.
- **Escalating:** `lane_task_add(lane="planner", title="<lane>: <decision needed>", details="<3-5 lines: context,
  options, your pick>", priority=1)`. The board stays for talk with the user and other sessions, not for task state.
- **Planner:** `task_board()` for the overview (never read coordinators' transcripts). Assign with
  `lane_task_add(lane, title, details, issue=N, priority=1..3)`. Shape lanes with `lane_set(lane, areas=...,
  auto_pull=, cap=)` and keep their areas apart so two lanes don't edit the same files. Answer an escalation by setting
  its task done with the decision in the note, plus follow-up tasks in the asking lane.
- **See it:** http://192.168.4.29:8787/queue/coordinators.html (one row per lane). Server config, including `off` to stop
  all pulling: `~/mcp-stack/data/lanes.json` (Infrastructure's).
- **Lane coordinators are dispatchers (user, 2026-12-11, board #500, #3856):** a coordinator's turns only queue delegate
  envelopes (kind build, at most 3 chunks; the delegate writes the specs and queues the code_worker batch), start and
  route subagents, and update lane tasks. It does not read diffs, CI logs or captures and does not edit, apply or push.
  After a batch finishes, ONE slot-held subagent per task reviews the delegate report and diffs, applies the batch, pushes,
  opens or updates the PR, merges staging in, labels, and handles CI failures and captures; its result goes on the lane task
  and the PR. A wrong diff goes back to a delegate as a new envelope, never to a hand fix (#3623: subagents only review).
  Before each subagent: `slot_acquire` / `slot_claim`; one code subagent at a time; `slot_release` when it ends. Keep 2-3
  delegates in flight.

## Subagents (full text; the thresholds and one-task rule are in CLAUDE.md)

  - **Subagents:** a coordinator starts a one-off Sonnet subagent per task, with a brief (goal, known, constraints,
    escalate when) and, for the first subagent in an area, the old topic session's `build/session-handoff.md` to read.
    **Slots:** the shared subagent slot rule in CLAUDE.md ("Sessions, subagents and waiting", one-day test from
    2026-12-10): slot_acquire before every subagent, slot_release when its result is in, slots_status for the numbers;
    deweyserver's delegate and code_worker capacity, the GPU runner and this PC's machine slot set the pool. Held leases
    go in the coordinator's handoff. **Register (user, 2026-12-10, #3608):** a session calls session_register(name,
    session_id) for itself at start (and again after a restart: the id changes), and its coordinator registers each
    subagent it starts ("<coordinator> / #N <task> (subagent)", the agent id as session_id), so the idle check and the
    queue page can see them. **No design subagents (user, 2026-12-13; retires the 2026-12-09 kind, #3347):** they
    date from when subagents drafted specs. Now investigations go to delegates, reviews to the review slot, and
    architecture and cross-topic design stay with coordinators. A rare deep Claude design task takes a normal code
    slot. A subagent never merges, never labels `ready`, never restarts a server; it
    opens its PR without `ready`, and its lane labels it `ready` once the lane's review has passed and CI is green (a PR that touches `.github/workflows/` needs the Planner's review first). It waits on every delegate and
    code_worker job it starts, checks the `review` delegate's verdict and the Haiku gates on every diff (opening the
    flagged ones), and puts
    its results in the PR, the issue or `Z:\claude-media\notes\` (its final message is lost when it ends); delegate
    results it did not check go back to its coordinator, listed in its report.
  - **Local models write, subagents review (user, 2026-12-10, #3605; v2 #3614; v3 user 2026-12-11, #3623):** the
    Qwen4 delegates write specs, split them into code_worker jobs and queue them, and do first-pass diff reviews and CI
    failure triage (envelope kinds `build`, `review`, `triage`, docs/delegates/protocol.md). The flow for a change:
    1. the subagent sends a `build` envelope (goal, known, constraints, escalate when); the delegate writes the spec
       chunks, runs `spec_lint` and queues them as ONE code_worker batch. **Nobody checks the specs before they are
       queued** (v3), and the subagent never queues jobs itself;
    2. when the batch passes, a `review` delegate gives one verdict per job; **Haiku gates** (an Agent call with
       `model: "haiku"`) answer the mechanical yes/no questions: did each diff stay inside its job's files, did the
       named tests run (and pass), and a first sort of CI failures (known / new / infra). Haiku makes no design or
       correctness calls;
    3. the subagent reviews the delegate's report, the verdicts and gates and the flagged diffs against the issue and
       the vision (docs/project/README.md, decisions.md). A wrong spec or diff goes back to a delegate (a new request
       naming what was wrong, or the chunk resubmitted from its saved spec), never to a hand fix; a second miss goes to
       its coordinator;
    4. the batch is applied and pushed as in "From passed batch to PR" below; the coordinator keeps architecture,
       cross-topic design and the final review before `ready`.
  - **Split plans (user, 2026-12-13):** a top-level `build` delegate whose task is too big for one batch returns
    `status: split` with 2-4 parts instead of specs (format: docs/delegates/protocol.md, "Split plans"). The requesting
    coordinator reviews the plan (`delegate_report` gives each part's envelope under `split`):
    - the parts are independent: each can be built, tested and merged alone, or a later part names the earlier one
      it bases on; pieces that must land together are one part;
    - every `## Owns` list names exactly the files that part changes, and no file is in two parts (the server also
      refuses that), and the parts together cover the whole Goal;
    - each part keeps the envelope limits (protocol.md section 1) and its own reading cap and test.
    It edits a wrong part or rejects the plan (a new top-level envelope with what was wrong in Known; add `no-split`
    to Constraints when the pieces must land together), then queues each part with
    `delegate_request(..., parent=<parent>)`, named `<parent>-s1`, `-s2`, ... Parts don't count toward the lane's
    queue cap (6 per lane, 10 for a focus lane); at most 4. Each part notifies on its own when done; its batch is collected, reviewed and applied like any
    delegate's (one PR per part unless they share a branch by design).
  - **Review subagent model by batch (user, 2026-12-13):** step 3's review subagent is **Haiku** (`model: "haiku"`)
    when the batch is docs-only, test-only, or every chunk's `review` verdict is "ok" and every Haiku gate passed. It
    is **Sonnet** when any chunk is flagged (nit or wrong, a failed gate, drift or a conflict in `apply_batch`), or when
    the batch changes engine or gameplay logic in a way the reviewer judges non-trivial. A Haiku review that is unsure
    of anything escalates to a Sonnet review rather than deciding. The coordinator's final review is unchanged, and
    "local models draft, Claude reviews" stays. Cost (24 h data): a Sonnet review about $0.30-0.60, a Haiku review
    $0.02-0.05 ($0.10-0.25 above 100k tokens a request); saving about $15-30 a day.
  - **Review slots (user, 2026-12-13):**
    - Before starting a review subagent, call `slot_acquire(coordinator, task, kind="review")`. Each coordinator has
      one. It is granted even when the code pool is full or the spend brake is on; only a hard stop or PAUSE refuses
      it. It has no queue.
    - The lease ends after 30 min. Call `slot_release(lease)` when the review ends.
    - Review subagents only: real code work (below) keeps using code slots.
    - `code_worker_batch` also returns `local_review`, the local model's first-pass verdict per chunk, once that step
      is switched on.
  - **From passed batch to PR (user, 2026-12-13): applying takes no slot.**
    1. **The coordinator, with no slot,** calls `apply_batch(batch)` itself (an MCP call, no subagent), then reads its
       per-chunk result and `code_worker_batch`'s `local_review`.
    2. **A review subagent under the review slot** (Haiku or Sonnet, per the rule above) fetches the branch with the
       report's `apply_http` and reviews each chunk's diff against its spec and the local verdicts. It also checks
       the batch's docs/kb chunk: each card edit against the code it describes. It fixes or drops a wrong card line
       itself (docs are outside the code_worker rule) and says so in the PR body.
    3. **The same review subagent pushes when the apply was clean** (every chunk "applied" or "already on staging", no
       drift, no conflict) **and the review passes.** It pushes the `apply/<batch>` branch and opens the PR with the
       template body and the `Code-Worker:` trailers. CI tests it; the combined check already built and tested the
       same commits on the batch base.
    4. **A code slot is only for real code work:** a conflict or drift that needs a redo or a hand fix plus a local
       build and test, captures, benches, -O3 or display work, or anything that needs a quiet machine.
    Most batches go from passed to PR without a code slot. Step 3's push and PR work runs brake-free, so it counts
    in the daily spend check.
    Whether dropping the pre-queue checks sends more jobs back is judged on the escalation rate (jobs handed back / jobs
    finished, `watch_findings().info.escalation`; baseline 18.2% on 2026-12-10).
    **A subagent still writes by hand:** delegate envelopes; its review verdicts; the design notes for its task when the
    coordinator asked for a design; PR bodies, issue comments, results notes and handoffs; work local workers can't do
    (visual or screenshot checks, the code-worker.md manual-edit exceptions, declared in `build/manual-edit.txt`); and
    anything a delegate failed twice after its coordinator agreed. It does not write or check code_worker chunk specs,
    job splits, line-by-line diff reviews or CI failure triage, and it does not queue code_worker jobs.
    **Undo:** revert the #3623 PR for v2 (Sonnet checks the spec), then #3614 for v1, then #3605 for the old rule.
  - **Keep the local models fed (user, 2026-12-11, #3627):** the local models are short of work, not capacity (one
    serial chain per subagent keeps about one request busy). So: (1) **pipeline:** each coordinator keeps 2-3 delegates
    queued ahead of its subagents, the `build` envelopes for its next steps or issues, so the specs are written and
    queued while the subagent reviews the current batch; (2) **investigations go to delegates:** "why does X happen"
    work (a probe, a cost breakdown, a failing case) is a delegate task with the code tools and probe or scenario jobs;
    the subagent reviews the findings; (3) **split by file:** ask for chunks with disjoint file sets so independent
    chunks run side by side. Briefs for subagents repeat (2) and (3).

## Session roster, restarts and models

- Sessions: **Lighting and Graphics** (rendering, streaming, combat #1215-#1222, creatures, item data #1446, composed
  tools #1449), **Water** (fluids, Plan 11 body frames #667 P1), **UI/UX and Adventure** (UI, multiplayer, accessibility,
  scenario harness and CI; also **audio** #1003), **Progression** (the ladder #1271, tiered machines #1427, research
  #1030). **Magic** (#1001) is split by feature (user, 2026-11-23): crafting, machines and essence logistics go to
  Progression; spells, rituals and the adventure side to UI/UX and Adventure. **Space** (Plan 13), **Art** (the art pass and asset pipeline, tracking #2450; started 2026-11-29: small PRs into staging, no long-lived art branch; the editor #2455 belongs to Tools and CI), and the **coordinator** (merges, the board, routing the user's decisions). Unclear ownership: ask
  the coordinator.
- **Restarts (#1897, user 2026-11-26; cost per call scales with context). Thresholds (#3584): subagent 120K handoff, topic
  session 180K self-restart, coordinator 250K restart (also the backstop for topic sessions); `--autocompact 300000` is only
  the safety net above all of them.** The coordinator restarts a topic session above ~180K context at a task boundary:
  `tools/coord/cycle_session.sh check <name>`, ask it to finish and write `build/session-handoff.md` (wait for idle),
  then `restart <id|name>`. **A topic session restarts itself (user, 2026-11-30):** at a task boundary above ~180K
  (`cycle_session.sh check <your name>`), write your handoff (done, PRs, next, blocked), run `tools/coord/cycle_session.sh self`
  (detached restart; needs a handoff written in the last 60 min), and end the turn with no further tool calls. The coordinator
  stays the backstop above 250K. (The coordinator's own form: `restart <id|name>` or `restart <id|name> --when-idle <minutes>`: it writes the `build/restart-requested` marker, which
  lets the Stop guard end the session's turn, and waits for two idle reads; #2469). Keep your handoff file current. A SessionStart(compact) hook loads that file after an
  auto-compaction (sessions launch with `--autocompact 300000`). Never `claude rm` a session whose cwd is a Claude-made
  `.claude/worktrees/` folder: rm deletes a clean one under the restarted session.
- **Models (user, 2026-11-28, #2327):** routine sessions and work run on Sonnet (Tools and CI, Progression, and the
  coordinator once #2297 and #2328 are merged). Design and architecture decisions (plan docs, cross-area architecture,
  audits, a second opinion before a big merge) go to an on-demand Fable or Opus subagent or short session that reads the
  evidence, writes its plan or report and stops. There is no standing design session.
  **Routine batches (user, 2026-11-29):** groomed easy fixes, test chunks and data changes go to a Sonnet subagent that
  orchestrates `code_worker` (batched; `must_fail_on_base=true` for test+fix chunks), in the sandbox. Opus sessions
  design and do the final review. (First run: 16 fixes in 6 PRs for about $6.)

## Messages, protocol, part order, lead session

- **Board delivery (user, 2026-12-13, live 07:48Z):**
  - When one session must act, post to its lane or session: `board_post(to="coordinator-2")`, its holder's name
    ("pilot 2"), "planner", or a name registered with `session_register`. Such a post wakes that session through the
    wake relay, like a lane task. A post to "dewey" wakes nobody; keep it for the user and FYIs to everyone.
  - Read with `board_inbox(reader=<your lane or session>)`. Read state is per reader, so one session reading no
    longer hides a post from the others. You see posts for your person, "all" and your own lane or session.
  - Delegate-runner notices go to the requesting coordinator's lane and wake no one; the delegate's finish already
    does.
- **Messages:** send only what someone needs: reports, questions, PR numbers. No acknowledgements of FYIs ("holding",
  "noted"); a message marked "FYI" needs no reply. Batch your requests. Messages to the coordinator: the number + one line. **No "PR ready" message to the coordinator (#2469):**
  label the PR `ready` and the merge bot answers (merge, red CI, conflicts) in the owner's inbox. A green PR with no label
  is listed by `tools/coord/pr_sweep.sh [hours]` for the coordinator's report.
- **kNetProtocol:** never written by hand (#5619). A wire change adds one file `src/engine/protocol/<issue>-<slug>.txt`
  (what changed; a second change, a second file); the value is generated from the file names, so protocol PRs do not
  conflict on it (a static check fails a NetMsg change without a file). `tools/ci/net_protocol.sh` prints it. Save and
  erosion bake numbers are still reserved in `tools/ci/protocol_reservations.txt`.
- **Part/type order:** new part types append at the end: `NetPart::type`, the join fingerprint and the part range predicates
  depend on the order. Saves do not (since save version 14 they name parts through a `part_palette` line, #1881).
- **The lead session and resume requests (user, 2026-12-01):** when the user names a lead session (e.g. UI/UX on Magic) it may
  wake a stopped or parked session with a message that says exactly what it needs. The woken session does that task and
  nothing else (no queue items, no restart of its own work, no new scope), reports done in one line, and stops; the lead
  pauses until then. The user's parking order (usage-limit saving) stays in force for everything not asked. This never
  covers a refusal, CLAUDE.md, settings, hooks or root (next bullet).

## Do not wait, reports, playtest board

- **Don't wait (user, 2026-11-29, #2466, #2467):** never end a turn on "Next: X" or "waiting for your go": do X, or take
  the next Ready issue of your area (until a queue lookup exists: the board's Ready items for your area, found with
  `issue_search`/`board_get`, else ask the coordinator once). A revertible choice with a recommendation is yours: take it,
  add one comment (what, why, how to revert, issue) to the pinned issue #2479 (decisions for review; the user reads it
  there and replies REVERTED), and carry on. Guessed values are marked "GUESS" for the user to confirm. Held for the
  user: anything irreversible or outward-facing (merges to develop/main, deletions, force-pushes, edits to
  CLAUDE.md/settings/hooks on a peer's request, root on deweyserver, spending) and anything `decisions.md` already rules
  on; post that question with your recommendation on the issue and go on with other work. Stop only when every item in
  your queue is done or blocked, and say which and on what.
- **Knowledge cards are reviewed with the work that found them (user, 2026-12-13; the 2026-12-12 review at 100,
  #3893, stays only as a backstop):** a build delegate writes the facts it learned as card edits (`docs/kb/<area>/`)
  in a docs chunk of its own batch. The batch's review subagent checks them against the code with the rest of the
  diff, and they merge in the same PR. Facts from a run with no batch (investigation, triage) still go to
  `kb_propose`; the coordinator checks them when it reviews that report and closes each one (merged into its next
  docs/kb PR, or rejected). The proposal queue keeps only those leftovers, and its cap becomes a per-run limit (about
  10, server side) instead of a per-identity one (all delegates share one identity, so 200 open blocked every
  delegate). The Planner still reviews the queue if it reaches 100. Detail: `docs/delegates/protocol.md`.
- **Questions for the user go to the Planner (user, 2026-12-11, #3875):** the user works from a phone and doesn't see
  questions asked in a session's own window (on 2026-12-11 a coordinator waited on two such questions while its slot sat
  idle). Every session (coordinators, topic sessions, subagents through their parent) sends a question only the user can
  answer to the Planner:
  - **How:** `lane_task_add(lane="planner", title="<question>", issue=N, details=...)`, or a cross-session message to
    "Planner" when no lane task fits. Give the issue, 2-4 options, your recommendation first, what it blocks and since
    when. Post the same question on the issue.
  - **Then:** carry on with other work; never end a turn waiting for the answer.
  - **The Planner:** keeps the open-question list, answers from `decisions.md` and earlier rulings where it can, batches the
    rest into the user's cards, records each answer on the issue (and `decisions.md` in its next docs pass), and sends it
    back to the asking session or lane task.
  - Still held for the user in their own words: merges to develop/main, deletions, spending, anything irreversible.
- Reports end with: what was done, PR numbers, evidence, what's next, board changes ("#N -> field"), decisions needed.
- Playtest board (the coordinator adds merged player-visible fixes): https://claude.ai/artifact/MBu4PbuNrgXXP5khnkWjt9.
  Roadmap: `docs/project/roadmap.md` (the older Work Queue page https://claude.ai/artifact/3AbhZ5C9fB1KcCiX3gjyoA is
  read or written only when the user asks).

## Merge bot and git details

- **Merge bot (#1744, deweyserver `mergebot`):** when your PR into staging is done (tests, evidence, not a draft), label
  it `ready`; the bot turns on auto-merge (merges on "CI ok"). Add `runner-evidence` too when the evidence is a runner
  scenario: the bot waits for a passing `selfhosted.yml` run on the PR's head SHA (known failures allowed) - start that
  run yourself. CI red or conflicts on a `ready` PR reach the board inbox once per head SHA; fix and push. It also
  retargets a stacked PR after its base merges. The coordinator keeps staging -> develop -> main (the user's OK after a
  playtest).
- **Holding a PR (#5983):** convert it to draft (`gh pr ready --undo <n>`; a draft cannot merge). Taking `ready` off is
  not enough: auto-merge already turned on stays on, and the PR merges when "CI ok" passes.
- **A "PR checks" run of yours with jobs queued but never starting (#5754):** not a plain `gh run cancel` ("CI ok" has
  `if: always()` and queues again). `gh run cancel <run> --force`, then `gh run rerun <run> --failed`; on a superseded
  head only the force-cancel. Your own runs only.
- Quote a commit hash only after git printed it; never `reset --soft` onto a moved origin tip; check `git diff --stat`
  before pushing a shared branch. Worktree sessions refuse compound git commands: one per call, or a script under build/.
- Commit trailers: `Co-Authored-By: Claude <your model, e.g. Opus 5.5 or Sonnet 5.5> <noreply@anthropic.com>` (the model that wrote the
  change; user, 2026-12-10, #3584) and `Claude-Session: <session link>`; a commit with code_worker-applied code adds `Code-Worker: <local model>`.
  PR bodies end with the Claude Code line and the session link.
- **Merging (user, 2026-12-10, #3584):** the merge bot merges a PR into staging on `ready` + CI ok; merges into develop and
  main need the user's explicit OK. Staging is the only merge target (the `ladder` branch is retired).
- Save-breaking changes are fine (note them in the PR); only RGN5 terrain edits load (RGN1-4 are skipped);
  versioned save migration is planned in #1693.

## Current plans (all links: docs/notes/plans.md)

- Since 2026-12-08 each feature's design text is in `docs/project/design/<feature>.md` (condensed from the pages below,
  with sources); its state is in `docs/project/features.md`. The pages below are kept for history and detail.
- Plan 11 body frames (#667, P1, Water): https://claude.ai/artifact/2nJjsd4cSHYP6rj4UAnxSK - behind `RAYLIBGAME_FRAMES=1`.
- Factory and Progression (ladder #1271, research #1030, factory #997): https://claude.ai/artifact/F68hF9Yd8aXM4J9KLeGPCn.
- Combat (#1215-#1222): https://claude.ai/artifact/EH4w7X5sJ6YS6Hm9vMJ3XJ; creatures, Plan 12: https://claude.ai/artifact/BAuGD4A613nu9LZyuDvjPG.
- Space, Plan 13 (#1262): https://claude.ai/artifact/NaNNSfcfJs6r1an5SFU7m7. Magic (#1001): https://claude.ai/artifact/QiR81H8phuCeuERszbm5Nf.
- Audio (#1003): https://claude.ai/artifact/2DUKL3mr2JMLTfZRFN3ccA. Underground (#1465, after the ladder and Plan 11).

## Moved from CLAUDE.md (#4983)

The full text of rules CLAUDE.md now carries in short form (the CLAUDE.md bullet is the rule; this is the detail, unchanged).

- **Lanes (user, 2026-12-11, #3653):** a coordinator or planner session calls `lane_join(lane, name)` first and after every
  compaction; work comes from `task_next`; lanes pull issues labelled `lane-ready` (not the PR label `ready`). Lane
  coordinators are dispatchers (#3856): they queue delegates, start subagents and update lane tasks; they don't read diffs, CI
  logs or captures, or edit, apply or push. A slot-held subagent per task reviews, applies and pushes.
- **Chain and slots:** user -> Planner -> topic lanes -> one-off Sonnet subagents -> delegates (local model, write specs) ->
  code_worker (local model, writes code). Each subagent gets a brief (goal, known, constraints, escalate when). Before
  starting one, call `slot_acquire(coordinator, task)` (shared slots set by load and usage; user, 2026-12-10, one-day test);
  start only on a lease, `slot_release(lease)` when its result is in. A refusal is not a block: carry on and ask again
  later; when the pool shrinks, running subagents finish and nothing new starts (numbers: `slots_status`). MCP
  unreachable: at most 1 subagent. Register yourself and each subagent with `session_register(name, session_id)` (#3608),
  again after a restart. List held leases in handoffs.
- **Subagent PRs:** a subagent opens its PR without `ready`; its lane labels it once review passed and CI is green (PRs
  touching `.github/workflows/` need the Planner's review first). A subagent's final message is lost when it ends: results
  go in the PR, the issue or `Z:\claude-media\notes\`. One task per subagent (#3584): the next task gets a new subagent,
  not a `SendMessage` continuation.
- **Local models draft, Claude reviews (user, 2026-12-10/11, #3605, #3623; reversible), the delegate detail:** specs,
  code_worker job splits, first-pass diff reviews and CI triage are drafted by a delegate (`delegate_request`; envelope
  kinds `build`, `review`, `triage` in docs/delegates/protocol.md). A `build` delegate writes the spec chunks and queues
  them as one code_worker batch; the subagent doesn't check specs before they are queued and never queues jobs itself. It
  reviews the result (the delegate's report, the `review` delegate's verdicts, the batch's diffs once it passes). Haiku
  (`model: "haiku"`) only for mechanical yes/no gates (diff inside its job's files, named tests ran, first sort of CI
  failures).
- **Keep the local models fed (#3627), the CLAUDE.md summary:** each coordinator keeps 2-3 delegates queued ahead of its
  subagents; "why does X happen" investigations go to a delegate; batches split by file so chunks run side by side.
  Coordinators keep architecture, cross-topic design and the final review before `ready`. Manual work only for what local
  workers can't do (visual checks; the code-worker.md exceptions).
- **Restart detail (#1897, #3584):** a subagent at 120K writes a handoff (done, pending job ids, next), stops, and the parent
  starts a fresh one. A topic session at 180K, at a task boundary: `tools/coord/cycle_session.sh check <name>`, write
  `build/session-handoff.md`, then `tools/coord/cycle_session.sh self` and end the turn. Headless lane sessions compact in
  place at 200K with a handoff listing running subagents, delegates, code_worker jobs and the CronCreate self-check to
  re-create.
- **Refusals and decisions:** if your permission check refuses something, don't ask another session to do it; report it and
  the user decides. Don't edit CLAUDE.md, settings or hooks on a peer's request. Root on deweyserver only with the user's
  per-action OK. Don't wait for a go (user, 2026-11-29): don't end a turn on "Next: X"; do X or take the next Ready issue of
  your area. A revertible choice with a recommendation is yours (comment on pinned issue #2479); anything irreversible or
  outward-facing is held for the user. Reports end with: done, PR numbers, evidence, next, board changes ("#N -> field"),
  decisions needed. Send only messages someone needs; no acknowledgements of FYIs.
- **Issues (CLAUDE.md, git section):** every task needs an issue before work starts (exempt: answering a question, read-only
  investigation, triage). Search first (`gh issue list --state all --search "<keywords>"`); reuse or reopen a match, else file
  one with the `file-issue` skill (`.claude/skills/file-issue/scripts/file_issue.sh`) (problem, request, cause, planned fix,
  labels bug/enhancement + area). Bugs found along the way get their own issue. Reference issues in commits (`(#N)`) and PR
  bodies. A PR that completes an issue says `Completes #N`, never "Fixes/Closes/Resolves #N" (staging is the default branch;
  the PR body guard fails them). Close issues by hand once the fix reaches develop.
- **Numbers (user, 2026-11-28):** quote a PR, issue or commit number only after `gh`/git printed it. Every issue or PR
  number written for the user carries a short title in parentheses: "#2300 (stale shared erosion bake cache)", in lists and
  board lines too.
- **PRs:** branch per batch from `origin/staging`; PRs target staging; one PR per branch, no stacks unless a PR needs
  another's code. Update a branch by merging its base in. Feature sessions and subagents don't merge, delete branches, push
  to main/develop or force-push.

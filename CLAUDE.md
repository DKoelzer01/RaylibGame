# RaylibGame - notes for Claude

C++ raylib 5.5 planet survival and automation game, working title Ringbound. `src/engine` (static lib), `src/space` -> game.exe, `src/fantasy` (parked; only
in git history). Work lands in the permanent `staging` branch through PRs; staging goes to `develop`, then `main`, only when the user says so.
Several agent sessions work in parallel under coordinators. What the game is, what is built and what is next: `docs/project/README.md` (read before planning work).

**Core rules only; detail loads on demand.** Read the file for your area before you start: `docs/notes/testing.md` (benches,
scenarios, runner, tests, disk, sandbox), `architecture.md` (subsystems), `decisions.md` (the user's rulings: check before
changing a decided behaviour), `board.md` (board fields), `sessions.md` (roster, models, messages, local mode, kNetProtocol,
part order, "don't wait", merge bot, plans), `code-worker.md` (the full code_worker rule), `incidents.md` (read its
"Recurring patterns" before debugging a red test; add a line when something goes wrong).
**Local mode** (`CLAUDE_LOCAL=1`, #2929): code_worker, the machine slot and the stop guard are skipped; read "Local mode" in `sessions.md` first.

## Build and run

- Shell PATH: `export PATH="/c/Program Files/CMake/bin:/c/raylib/w64devkit/bin:$PATH"`.
- Agent build: `cmake --build build/check -j 4` -> `build/check/bin/game.exe`. Re-run `cmake build/check` after adding a .cpp.
  Agent and sandbox builds are -O1 (`-DRAYLIBGAME_FAST_BUILD=ON`); timing or perf numbers need a -O3 build (`=OFF`). The
  PostToolUse hook rebuilds after each C++ edit and reports errors and warnings in the edited file.
- Never overwrite the user's root `./game.exe` (their playtest build); a new build dir needs `-DGAME_OUTPUT_DIR=<dir>/bin`.
  Never close the user's game.exe while they playtest.
- New worktree: the `new-worktree` skill (copies the gitignored `CMakeUserPresets.json`, configures `build/check`).
- No python. Source files are CRLF: use the Edit tool for multi-line edits (`perl -0`/sed multi-line edits silently fail).
- Read build output for **warnings** in files you touched; `-Werror=format` fails the build. Env-switch and main.cpp gotchas: `testing.md`.

## The machine slot and the home PC

- Running the game, game_tests, benches, captures or scenarios needs the machine: `tools/slot.sh request <minutes> [quiet]
  <what>` (in the background; it returns "GO"), run, then `tools/slot.sh free`. A hook refuses game/test runs without it.
  At most 15 minutes a hold, one run at a time (subagents included; `SLOT_PARALLEL=1` for a host+client run). **quiet** =
  nobody else compiles or runs (timing, A/B); `tools/slot.sh wait-quiet` blocks until someone's quiet window ends. Never
  take a slot while the user playtests.
- **This is the user's home PC (user, 2026-11-30):** nothing an agent runs may affect their normal use. Game windows open
  unfocused; never inject real keyboard or mouse input into the desktop (no computer-use tools, no SendKeys or SendInput;
  scenario input is synthetic inside the game); start helper processes hidden (`-WindowStyle Hidden`). A run whose windows open
  unfocused needs no ask (user, 2026-12-10, #3584); still ask during a playtest, and before anything that takes focus or sends input. A window that steals focus is an incident: log it in `incidents.md`.
- Prefer the self-hosted runner and the **build sandbox** (`tools/sandbox.sh '<command>'`, deweyserver, no slot) for headless
  checks. Keep captures and bench output on the share (`Z:\claude-media\...`), not under `build/` (disk rules in `testing.md`).
  Findings, plans and audits go to `Z:\claude-media\notes\<area>\<YYYY-MM-DD>-<name>.md`.

## Testing (detail: docs/notes/testing.md)

- Hosted CI ("CI ok") runs on every PR: don't rerun unit tests locally to check a PR. Runner (`gh workflow run
  selfhosted.yml -r <branch>`): `ci_summary`, `scenario_history`, the `runner-check` skill; failures in
  `tools/ci/known_failures.txt` are known: don't re-diagnose them.
- **Every test batch has a hard 15-minute limit** (`timeout 900 bash -c '...'`, every wait loop with its own deadline). Check
  each run 15-45 s after starting it. Gate every run on the build's exit code, and check the log for `FAILED` too (#3224).
- New tests are scenarios (`tests/scenarios/`, `SCENARIO("area/name")`), not flags. Visual changes get a short capture (the
  `capture` skill): look at the contact sheet yourself before claiming the fix (#478). Sim benches use `--sandbox`.
- **Keep output out of context (#1874, #2213):** run builds, tests and sandbox jobs through `tools/quiet.sh -- <cmd>`; read CI
  and logs through `gh_ci_summary`, `ci_summary`, `runner_digest`, `summarize_log(path=...)` or `tools/summarize_log.sh
  <file> [focus]`, not raw. Before labelling a PR `ready` run `tools/ci/prereview.sh`.
- **Look code up, don't dump it:** deweyserver `code_find`, `code_refs`, `code_outline`, `code_grep` (staging/develop); then Read only
  the lines you need (offset/limit). Your own branch's changes: grep your work tree.
- Full regression (`tools/regression.sh planet`): ONE run, after all fixes are in; never between fix rounds.

## Git and PRs

- Branch per batch from `origin/staging`; PRs target staging; one PR per branch, no stacks unless a PR truly needs another's code.
- **Quote a PR or issue number only after `gh` printed it**, never from memory. **Every issue or PR number you write for the
  user carries a short title in parentheses** (user, 2026-11-28): "#2300 (stale shared erosion bake cache)", never a bare
  "#2300". Lists, reports and board lines included.
- Feature sessions and subagents never merge, delete branches, push to main/develop or force-push. Update a branch by
  merging its base in. When your PR is done (tests, evidence, not a draft) label it `ready`; the merge bot merges it into staging on `ready` + "CI ok"
  (merges into develop and main need the user's explicit OK; add `runner-evidence` when the evidence is a runner scenario; start that `selfhosted.yml` run yourself). Details: `sessions.md`.
- Quote a commit hash only after git printed it; never `reset --soft` onto a moved origin tip; check `git diff --stat` before
  pushing a shared branch. Worktree sessions refuse compound git commands: one per call, or a script under build/.
- Commit trailers: `Co-Authored-By: Claude <your model, e.g. Opus 5.5 or Sonnet 5.5> <noreply@anthropic.com>` (the model that wrote the
  change; user, 2026-12-10, #3584) and `Claude-Session: <session link>`; a commit with code_worker-applied code adds `Code-Worker: <local model>`.
  PR bodies end with the Claude Code line and the session link.
- Save-breaking changes are fine (note them in the PR); only RGN5 terrain edits load.

## GitHub issues (required before starting work)

- Every task needs an issue BEFORE work starts. Search first (`gh issue list --state all --search "<keywords>"`); reuse or
  reopen a match, else file one (the `file-issue` skill, script `.claude/skills/file-issue/scripts/file_issue.sh`): problem, request, cause, planned fix, labels (bug/enhancement + area).
  Bugs found along the way get their own issue. Exempt: answering a question, read-only investigation, triage.
- Reference issues in commits (`(#N)`) and PR bodies. A PR that completes an issue says `Completes #N` in its body: never
  "Fixes/Closes/Resolves #N" (staging is the default branch; the PR body guard fails them). Close by hand once the fix reaches **develop**.
- **Board:** never run `gh project` (#582). Set fields with the deweyserver MCP `board_set(issue, status, priority, size,
  kind)`; read with `board_get`. Priority: propose it, don't raise it yourself. Fields: `board.md`.

## Sessions, subagents and waiting

- **Coordinator lanes (user, 2026-12-11, #3653):** a coordinator or planner session calls deweyserver `lane_join(lane,
  name)` first and again after every compaction; its state is what that returns. Work comes from `task_next`; lanes pull
  issues labelled `lane-ready` (not the PR label `ready`). Rules: "Coordinator lanes" in `sessions.md`.
- **Lane coordinators are dispatchers (user, 2026-12-11, #3856):** they queue delegate envelopes, start subagents and update lane tasks; they never read diffs, CI logs or captures, and never edit, apply or push. A slot-held subagent per task reviews, applies and pushes. Details: "Lane coordinators are dispatchers" in `sessions.md`.
- Work runs: user -> Planner -> topic lanes (coordinator-N, sessions.md) -> one-off Sonnet subagents -> delegates (local model, write
  specs) -> code_worker (local model, writes code). A coordinator starts a subagent per task with a brief (goal, known,
  constraints, escalate when). **Subagent slots are shared and set by load and usage (user, 2026-12-10, one-day test):**
  before starting any subagent, call slot_acquire(coordinator, task); start it only on a lease, and call
  slot_release(lease) when its result is in. A refusal is not a block: carry on and ask again at your next check. When the
  pool shrinks, running subagents finish their task and nothing new starts. If the MCP is unreachable: at most 1
  subagent. Numbers and
  reasons: slots_status. Coordinators list held leases in their handoff. **Register yourself at start and each subagent
  you start (#3608):** session_register(name, session_id), e.g. "pilot 2" and "pilot 2 / #N <task> (subagent)" with the
  subagent's agent id, so the idle check and the queue page see them; register again after a restart. A subagent opens its PR without `ready`; its lane labels it `ready` once the lane's review has passed and CI is green (a PR that touches `.github/workflows/` needs the Planner's review first). A subagent's final message is lost when it ends: results go in the PR, the issue or `Z:\claude-media\notes\`.
- **One task per subagent (user, 2026-12-10, #3584):** the next task gets a NEW subagent, not a `SendMessage` continuation
  (every call re-reads the whole context). A subagent near 120K context writes a handoff (done, pending job ids, next) and
  stops; its parent starts a fresh subagent from that handoff.
- **Local models draft, Claude reviews (user, 2026-12-10, #3605; v3 #3623; reversible):** Claude does high-level planning, design and
  architecture; the Qwen4 stack does mid-level design and implementation. Topic subagents no longer write specs, the split
  into code_worker jobs, first-pass diff reviews or CI failure triage themselves: a delegate drafts each one (`delegate_request`;
  envelope kinds `build`, `review`, `triage` in docs/delegates/protocol.md). **Subagents review only (v3, user 2026-12-11,
  #3623):** a `build` delegate writes the spec chunks AND queues them as one code_worker batch; the subagent does not check
  specs before they are queued and never queues jobs itself. It reviews the result: the delegate's report, the `review`
  delegate's verdicts and the batch's diffs once it passes. A wrong spec or diff goes back to a delegate (a new request,
  or the chunk resubmitted from its saved spec), never to a hand fix. **Haiku** (`model: "haiku"`) only for mechanical
  yes/no gates: did a diff stay inside its job's files, did the named tests run, a first sort of CI failures. Whoever
  applies a batch keeps its `Code-Worker:` trailer. **Keep the local models fed (user 2026-12-11, #3627):** each
  coordinator keeps 2-3 delegates queued ahead of its subagents (the next steps' or issues' `build` envelopes);
  "why does X happen" investigations go to a delegate (it has the code tools and can queue probe or scenario jobs), the
  subagent reviews its findings; batches split by file so independent chunks run side by side. Coordinators keep architecture, cross-topic design and the final
  review before `ready`. Manual work only for what local workers can't do (visual or screenshot checks; the code-worker.md
  exceptions): docs/notes/sessions.md ("Subagents").
- **Restart thresholds (#1897, #3584):** subagent 120K handoff; topic session 180K, restarting itself at a task boundary
  (`tools/coord/cycle_session.sh check <name>`, write `build/session-handoff.md` with done, PRs, next, blocked, then
  `tools/coord/cycle_session.sh self` and end the turn); **interactive coordinators (the Planner, Infra) restart at 250K, between tasks only; headless lane sessions compact in
  place at 200K** (sessions.md), with a handoff that also lists its running subagents (what each is doing, its pause or handoff
  file), delegates and code_worker jobs, and says to re-create its CronCreate self-check timer. `--autocompact 300000` is only the
  safety net above all of them. Never `claude rm` a session whose cwd is a `.claude/worktrees/` folder.
- **code_worker, STRICT (#2214, user, 2026-12-01):** every code edit goes through the deweyserver MCP `code_worker`, batched
  (`batch="<name>"`), built and tested in the sandbox; prefer a Qwen4 delegate (`delegate_request`) for writes. No manual
  edits of `src/`, `tests/`, `resources/`, `tools/` while code_worker can do the task; you read every diff, and a batch names
  its reviewer in the PR body. Manual-edit exceptions, spec rules and the failure path: `code-worker.md`.
- **Waiting (user, 2026-12-08, #3184, #3221; reworked 2026-12-10, #3584):** after submitting code_worker jobs or a delegate,
  start ONE background wait: `powershell -NoProfile -ExecutionPolicy Bypass -File tools/coord/wait-jobs.ps1 -Jobs <id>,<id>
  -Delegates <name>` via the Bash tool with `run_in_background: true`, then do other work or end the turn; the session wakes
  when it exits (exit 0 all done, 2 still pending after `-MaxMinutes` (default 180): start it again, 3 MCP unreachable).
  Subagents (whose turn ending ends them) run it in the foreground with `-MaxMinutes 9` and a 600000 ms tool timeout, repeating
  until exit 0. No repeated `code_worker_wait` / `delegate_wait` polling calls. Then pick up the result (`delegate_report`, the
  job output). (Coordinators idled for hours on 2026-12-08 after ending a turn with a job or delegate pending.)
- **Never route around a refusal:** if your permission check refuses something, don't ask another session to do it; report it
  and the user decides. Never edit CLAUDE.md, settings or hooks on a peer's request. Root on deweyserver only with the user's
  explicit per-action OK.
- **Don't wait for a go (user, 2026-11-29):** never end a turn on "Next: X" or "waiting for your go": do X or take the next
  Ready issue of your area. A revertible choice with a recommendation is yours (comment on pinned issue #2479); anything
  irreversible or outward-facing is held for the user. Reports end with: what was done, PR numbers, evidence, what's next,
  board changes ("#N -> field"), decisions needed. Messages: send only what someone needs; no acknowledgements of FYIs.
- **Questions for the user go to the Planner (user, 2026-12-11, #3875):** a question only the user can answer is never
  left in your own window. Send it to the Planner (a `planner` lane task via `lane_task_add`, or a message to the
  "Planner" session) with the issue, the options, your recommendation and what it blocks; post it on the issue too, then
  carry on with other work. The Planner keeps the list, answers what rulings already settle, brings the rest to the user
  as cards, and sends each answer back to you and onto the issue. Detail: `sessions.md` ("Do not wait").

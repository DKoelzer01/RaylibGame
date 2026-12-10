# RaylibGame - notes for Claude

C++ raylib 5.5 planet survival and automation game, working title Ringbound. `src/engine` (static lib), `src/space` -> game.exe, `src/fantasy` (parked; only
in git history). Work lands in the permanent `staging` branch through PRs (the `ladder` branch was merged into staging and
deleted on 2026-11-29, #2381); staging goes to `develop`, then `main`, only when the user says so. (`staging` replaced the old
`m84-integration` on 2026-11-26, #1870.) Several agent sessions work in parallel under a coordinator.

**Project source of truth (user, 2026-12-08):** what the game is (vision, working title Ringbound), what is built, what is
next and what waits on the user live in `docs/project/`. Read `docs/project/README.md` before planning work.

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

This file is the core rules. Detail lives in `docs/notes/` - read the file for your area before you start:
`testing.md` (benches, scenarios, profiler, regression, runner), `architecture.md` (subsystem notes: erosion, sky, HDR,
multiplayer, caves, streaming, fluids...), `decisions.md` (the user's rulings by area and date - check before changing
a behaviour the user decided), `plans.md` (retired 2026-12-08: the plan docs' history; each feature's design is now in
`docs/project/design/<feature>.md`), `board.md` (board commands and field ids),
`incidents.md` (mistakes we made and the patterns behind them - read its "Recurring patterns" before debugging a red
test; add a line when something goes wrong).

## Build and run

- Shell PATH: `export PATH="/c/Program Files/CMake/bin:/c/raylib/w64devkit/bin:$PATH"`.
- Agent build: `cmake --build build/check -j 4` -> `build/check/bin/game.exe`. Re-run `cmake build/check` after adding a .cpp.
  Agent and sandbox builds compile at -O1 (`-DRAYLIBGAME_FAST_BUILD=ON`, #1758); playtest builds and the runner stay -O3.
  Timing or perf numbers on this PC need a -O3 build (`-DRAYLIBGAME_FAST_BUILD=OFF`).
  The PostToolUse hook rebuilds after each C++ edit (low priority, -j 4, skipped during someone else's quiet window) and
  reports errors and warnings in the edited file.
- Never overwrite the user's root `./game.exe` (their playtest build); a new build dir needs `-DGAME_OUTPUT_DIR=<dir>/bin`.
  Never close the user's game.exe while they playtest; old bench or regression copies may be stopped.
- New worktree: copy the gitignored `CMakeUserPresets.json` in; configure with `-DGAME_OUTPUT_DIR=<worktree>/build/check/bin`;
  if the first configure fails reading `a.exe` (antivirus scan), rerun it. (The `new-worktree` skill does this.)
- No python. Source files are CRLF: use the Edit tool for multi-line edits (`perl -0`/sed multi-line edits silently fail).
- Read build output for **warnings** in files you touched (#1378); `-Werror=format` fails the build since #1382.
- An env switch with a typo silently runs the default path: grep the exact `getenv`/`EnvFlag` name before an A/B.
  `EnvFlag()` treats unset, "", "0", "false", "off" as off.
- Gotcha: some of main.cpp's argv loops (the early ones and the one-line ones) are a braceless `for (...) if (...)`; a new
  `if` before such a body steals it. The main flag loop is braced.

## The machine slot (one session at a time, #1477)

- Running the game, game_tests, benches, captures or scenarios needs the machine: `tools/slot.sh request <minutes> [quiet]
  <what>` (run it in the background; it queues you and returns "GO" when the machine is yours), run, then
  `tools/slot.sh free`. A PreToolUse hook refuses game/test runs without the slot. `tools/slot.sh status` shows the
  holder and the queue. At most 15 minutes a hold; batch your runs into one request.
- **One run at a time, subagents included:** a subagent shares its session's slot, so the guard also refuses a game/test
  launch while another run is going. A run that needs a host and a client together puts `SLOT_PARALLEL=1` in the command.
- **quiet** = nobody else compiles or runs (timing, A/B, screenshots). During someone else's quiet window builds are
  refused: `tools/slot.sh wait-quiet` blocks until it ends. Never take a slot while the user playtests (the coordinator
  holds it as `playtest`).
- **This is the user's home PC (user, 2026-11-30, after spike S6 #2589 typed and clicked into their session):** nothing an
  agent runs may affect their normal use. Game windows an agent starts open unfocused (benches and `--play-new` already do,
  #387); never inject real keyboard or mouse input into the desktop (no computer-use or desktop-control tools, no SendKeys or
  SendInput; scenario input is synthetic inside the game); start helper processes hidden (`-WindowStyle Hidden`, no new
  console window). Ask the user before any run that opens a window while they are at the PC; a slot guards only session
  against session. A window that steals focus is an incident: log it in `docs/notes/incidents.md`.
- **Disk (#2065, user 2026-11-30):** C: fills with run output under `build/` (one bench run was 9.6 GB). Keep captures and bench
  output on the share (`Z:\claude-media\...`, the recorder already writes there); a scratch run folder under `build/` older
  than 2 days is moved to `claude-media/agent-runs/<checkout>/` by `tools/coord/disk_sweep.sh [--do] [--pressure]`
  (also removes `build/gns`, `build/o3` unused for 7 days, old logs, merged clean worktrees). The coordinator runs it when C:
  has under 20 GB free; delete your own scratch folders when a run is judged.
- **Notes of note live on the share (user, 2026-11-30):** findings, plans, reviews, audits and design write-ups go to
  `Z:\claude-media\notes\<area>\<YYYY-MM-DD>-<name>.md` (`media_list`/`media_get` read them; link the file from its issue
  or PR), not only in a worktree's `build/` folder: deleting a worktree loses what is left there. Handoff files stay in
  `build/` (the restart reads them), but anything the next session or the user should still find in a week is also copied
  to the share. Decisions for `docs/notes/` stay in the repo.
- Prefer the self-hosted runner for headless checks (below); this PC is for what needs a real display or the user's machine.
- **Build sandbox on deweyserver** (no slot needed, nothing runs on this PC): `tools/sandbox.sh '<command>'` pushes your
  last commit to a scratch ref (not your branch: push that yourself; #2127), builds it there (Linux headless, warm ccache: seconds to minutes) and runs the command with `$GAME`/`$TESTS`, e.g.
  `'$TESTS --gtest_brief=1'`, `'$GAME --seed 42 --bench 1 --test-terrain-gpu'`, `'$GAME --seed 42 --bench 1 --cave-stats 400'`
  (cave tools need `--bench 1` to create the world). Use it while the user playtests and for compile/unit/headless loops.

## Testing (detail: docs/notes/testing.md)

- **Where tests run (#1016, `.github/CI.md`):** hosted CI ("CI ok", every PR: Windows + Linux builds, game_tests, static
  checks) - don't rerun unit tests locally to check a PR; the **deweyserver runner** (`gh workflow run selfhosted.yml -r
  <branch>`: GPU bit-exactness, headless scenarios, server/join tests, the headless regression half); **this PC** for
  rendering, UI, camera feel, timing, the local regression half and playtest builds. Read CI with REST, wait with a deadline.
- Runner results: the deweyserver MCP `ci_summary(run|branch)` (failures tagged known/NEW, no log download) and
  `scenario_history(name)` (recent results, pass rate); the `runner-check` skill starts or waits for a run. Known
  failures are listed in `tools/ci/known_failures.txt` with their issues: don't re-diagnose those.
- Skills: `capture` (record and look), `runner-check`, `new-worktree`, `file-issue`; coordinator: `merge-pr`,
  `playtest-build`, `morning-report`.
- **Every test batch has a hard 15-minute limit** (`timeout 900 bash -c '...'`, per-test timeouts inside, every wait
  loop with its own deadline). Check each run 15-45 s after starting it.
- Light tests per change: the benches/scenarios for the feature and its neighbours. New tests are scenarios
  (`tests/scenarios/`, `SCENARIO("area/name")`), not flags. Unit tests: GoogleTest blocks under `RAYLIBGAME_UNIT_TESTS`.
- **Record what you verify (#478):** visual or on-screen behaviour changes get a short capture (the `capture` skill);
  look at the contact sheet yourself before claiming the fix; report the capture path.
- **The camera shows what a test tests**, and follows it. **Sim benches use `--sandbox`.** A bench camera inside terrain
  looks like a rendering bug (#1428); #1442 flags it. Fix benches, not features (jump, turn, lift the camera).
- Gate every run on the build's exit code (`cmake --build ... > log && game.exe ...`).
- **A green exit code is not a pass (#3224):** a sandbox run once returned 0 with a test failing. Before pushing or
  labelling, check the log for `FAILED` (and the PASSED count against the tests that ran), not only the exit code.
- **Keep output out of context (#1874):** run builds, tests, benches and sandbox jobs through `tools/quiet.sh -- <cmd>`
  (errors, FAIL lines, a PASS count and the log path; full log in `build/logs/`; it keeps the exit code). Before asking
  for review or labelling a PR `ready`, run `tools/ci/prereview.sh` (scope, size, line endings, debug leftovers,
  protocol/save touches, static checks).
- **Summaries before raw output (#2213, user 2026-11-28):** don't read raw CI logs, runner logs or long build/test
  output into your context. CI: `gh_ci_summary`, `ci_summary`, `runner_digest`. Logs on deweyserver: the MCP's
  `summarize_log(path=...)`. Logs on this PC: `tools/summarize_log.sh <file> [focus]`. They return <=15 lines with
  the exact errors and file:line; open the log only for the detail you still need.
- **Look code up, don't dump it:** the deweyserver MCP `code_find` (definitions), `code_refs` (uses), `code_outline` (a
  file's symbols with lines) and `code_grep` answer for staging/develop in a few lines (#1875); then Read only
  the lines you need (offset/limit). Your own branch's changes: grep your work tree.
- Full regression (`tools/regression.sh planet`): ONE run, after all fixes are in and PRs are merge-ready; never between fix rounds.
- Perf numbers are invalid while another session compiles or runs: take a quiet slot for timing.

## Git and PRs

- Branch per batch from `origin/staging`; PRs target staging. **One PR per branch off the
  base; no stacks** unless a PR truly needs another's code (then say so). Stacked PRs: GitHub doesn't retarget the next
  one - PATCH its base, then `PUT pulls/N/update-branch` (a retarget alone runs no CI).
- **Quote a PR or issue number only after `gh` printed it** (the `gh pr create` / `file_issue.sh` output), never from
  memory: wrong numbers cost a correction round each. Messages to the coordinator: the number + one line.
- **Every issue or PR number you write for the user carries a short title in parentheses** (user, 2026-11-28):
  "#2300 (stale shared erosion bake cache)", never a bare "#2300". Lists, reports and board lines included.
- Feature sessions never merge, delete branches, push to main/develop or force-push (not even a fresh branch). Update a
  branch by merging its base in.
- **Merge bot (#1744, deweyserver `mergebot`):** when your PR into staging is done (tests, evidence, not a draft), label
  it `ready`; the bot turns on auto-merge (merges on "CI ok"). Add `runner-evidence` too when the evidence is a runner
  scenario: the bot waits for a passing `selfhosted.yml` run on the PR's head SHA (known failures allowed) - start that
  run yourself. CI red or conflicts on a `ready` PR reach the board inbox once per head SHA; fix and push. It also
  retargets a stacked PR after its base merges. The coordinator keeps staging -> develop -> main (the user's OK after a
  playtest).
- Quote a commit hash only after git printed it; never `reset --soft` onto a moved origin tip; check `git diff --stat`
  before pushing a shared branch. Worktree sessions refuse compound git commands: one per call, or a script under build/.
- Commit trailers: `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` and `Claude-Session: <session link>`; PR
  bodies end with the Claude Code line and the session link.
- Save-breaking changes are fine (note them in the PR); only RGN5 terrain edits load (RGN1-4 are skipped);
  versioned save migration is planned in #1693.

## Sessions and coordination (user, 2026-11-19 on)

- **How work runs now (user, 2026-12-08, #3224):** the user -> duet (the user's Claude chat; optional) -> the
  coordinators -> one-off Sonnet topic subagents -> delegates (local model, write specs) -> code_worker (local model,
  writes code and tests). The old permanent topic sessions are archived; the areas named below are still the ownership
  map. `docs/queues/` (retired 2026-12-08) and the stop guard (off since 2026-12-04) no longer describe how work runs;
  what is next comes from `docs/project/roadmap.md`.
  - **Two coordinators:** **Pilot 2** (merges, promotion staging -> develop -> main, the board, everything not listed
    next) and **RaylibGame Local Work** (the AI/ML stream: the model runtime #3104, #3105, training data, the creature
    and humanoid minds, the Qwen4 serving stack). Each sets board Status only on its own issues. Either announces a
    restart or config change of the Qwen4 servers (llm-small, this PC's :8096) to the other first and waits for its go.
  - **Subagents:** a coordinator starts a one-off Sonnet subagent per task, with a brief (goal, known, constraints,
    escalate when) and, for the first subagent in an area, the old topic session's `build/session-handoff.md` to read.
    At most **2 active code subagents per coordinator**: deweyserver's delegate and code_worker capacity, the one GPU
    runner and this PC's one machine slot are the limit, not sessions. **Plus one design-only subagent (user,
    2026-12-09, #3347):** design notes, reviews and research; it writes no code, queues no delegate or code_worker jobs,
    runs no CI and takes no machine slot. A subagent never merges, never labels `ready`, never restarts a server; it
    opens its PR without `ready`, and its own coordinator reviews it and labels it. It waits on every delegate and
    code_worker job it starts, reviews every diff, and puts its results in the PR, the issue or
    `Z:\claude-media\notes\` (its final message is lost when it ends); delegate results it did not review go back to its
    coordinator, listed in its report.
  - **One task per subagent (user, 2026-12-10, #3584):** the next task gets a NEW subagent, not a `SendMessage`
    continuation of the old one (every call re-reads the whole context). A subagent near 120K context writes a handoff (done,
    pending job ids, next) and stops; its parent starts a fresh subagent from that handoff.
  - **Coordinators restart at 250K context, between tasks only (user, 2026-12-10, #3584).** Its handoff lists done, PRs,
    next, blocked, its running subagents (what each is doing, its pause or handoff file), delegates and code_worker jobs,
    and says to re-create its self-check timer (CronCreate) after the restart.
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
- **code_worker, STRICT RULE (#2214; user 2026-11-28, made strict 2026-12-01):** every code edit goes through the
  deweyserver MCP `code_worker`, in every session (feature sessions, subagents, the coordinator). **No manual edits
  of source, tests, shaders or data** (`src/`, `tests/`, `resources/`, `tools/`) with Edit, Write or sed while
  code_worker can do the task. This holds until the user lifts it, or code_worker shows it can't carry it (below).
  - **How:** batched (`batch="<name>"`, several independent chunks at once). Read code_worker's own help for the size
    and step limits (they change with the model; don't copy them here). A job that exceeds them is split, not edited by hand.
    Pin every value, name, input and the test in the spec; for files over ~1,000 lines give the function, its line range
    and the insertion point; test+fix chunks set `must_fail_on_base=true`. Build and test in the sandbox
    (`tools/sandbox.sh`); `code_worker_batch(name)` gives one `apply` command.
  - **Delegates first (user, 2026-12-08, #3184):** prefer a Qwen4 delegate (`delegate_request`, `tools/delegate.sh`) for
    writes; call code_worker directly only for what a delegate can't take.
  - **Waiting (user 2026-12-08 #3184, #3221; reworked 2026-12-10 #3584):** after submitting code_worker jobs or a delegate,
    start ONE background wait: `powershell -NoProfile -ExecutionPolicy Bypass -File tools/coord/wait-jobs.ps1 -Jobs
    <id>,<id> -Delegates <name>` via the Bash tool with `run_in_background: true`, then do other work or end the turn; the
    session wakes when it exits (exit 0 all done, 2 still pending after `-MaxMinutes` (default 180): start it again, 3 MCP
    unreachable). Subagents (whose turn ending ends them) run it in the foreground with `-MaxMinutes 9` and a 600000 ms
    tool timeout, repeating until exit 0. No repeated `code_worker_wait` / `delegate_wait` polling calls. Then pick up the
    result (`delegate_report`, the job output). (Two coordinators idled for hours on 2026-12-08 after ending a turn with a
    job or delegate pending and nothing to wake them.)
  - **Review:** you read every diff (passing tests don't prove it right). Nits only: apply as-is. Anything else: fix the
    spec and rerun the chunk, don't patch the diff by hand. Each batch names its reviewer in the PR body (the session or
    role that reads every diff before `ready`).
  - **Manual edits allowed only when** code_worker can't do the task: a job failed twice after the spec was
    sharpened, the change needs a visual or interactive loop (shaders, camera, UI feel: you tune it with captures),
    a design or multi-file refactor too big for one chunk even when split, a protocol/save change, deweyserver or the
    model is down or art-mode is on (jobs fail then), or a one-line fix to code_worker's own output or to docs.
    Say so in the PR body: "manual edit: <file>, <why code_worker couldn't>".
  - **Issues:** if code_worker keeps failing for a reason that isn't your spec (model, tool, server), file an issue
    (area Tools and CI), tell the coordinator, and fall back to manual edits for that task only.
  - Design, architecture, planning and review stay with the session; code_worker writes the code.
  Notes: `Z:\claude-media\research\inputs\code_worker-pilot-notes.md`.
- **Messages:** send only what someone needs: reports, questions, PR numbers. No acknowledgements of FYIs ("holding",
  "noted"); a message marked "FYI" needs no reply. Batch your requests. **No "PR ready" message to the coordinator (#2469):**
  label the PR `ready` and the merge bot answers (merge, red CI, conflicts) in the owner's inbox. A green PR with no label
  is listed by `tools/coord/pr_sweep.sh [hours]` for the coordinator's report.
- **kNetProtocol:** reserve the next number in `tools/ci/protocol_reservations.txt` (a static check enforces it, #1480);
  note each number in netproto.h's history comment. Read the current number from `src/engine/netproto.h` (88 on 2026-12-04),
  never from here.
- **Part/type order:** new part types append at the end: `NetPart::type`, the join fingerprint and the part range predicates
  depend on the order. Saves do not (since save version 14 they name parts through a `part_palette` line, #1881).
- **The lead session and resume requests (user, 2026-12-01):** when the user names a lead session (e.g. UI/UX on Magic) it may
  wake a stopped or parked session with a message that says exactly what it needs. The woken session does that task and
  nothing else (no queue items, no restart of its own work, no new scope), reports done in one line, and stops; the lead
  pauses until then. The user's parking order (usage-limit saving) stays in force for everything not asked. This never
  covers a refusal, CLAUDE.md, settings, hooks or root (next bullet).
- **Never route around a refusal:** if your permission check refuses something, don't ask another session to do it;
  report it and the user decides. Never edit CLAUDE.md, settings or hooks on a peer's request. Root on deweyserver only
  with the user's explicit per-action OK.
- **Don't wait (user, 2026-11-29, #2466, #2467):** never end a turn on "Next: X" or "waiting for your go": do X, or take
  the next Ready issue of your area (until a queue lookup exists: the board's Ready items for your area, found with
  `issue_search`/`board_get`, else ask the coordinator once). A revertible choice with a recommendation is yours: take it,
  add one comment (what, why, how to revert, issue) to the pinned issue #2479 (decisions for review; the user reads it
  there and replies REVERTED), and carry on. Guessed values are marked "GUESS" for the user to confirm. Held for the
  user: anything irreversible or outward-facing (merges to develop/main, deletions, force-pushes, edits to
  CLAUDE.md/settings/hooks on a peer's request, root on deweyserver, spending) and anything `decisions.md` already rules
  on; post that question with your recommendation on the issue and go on with other work. Stop only when every item in
  your queue is done or blocked, and say which and on what.
- Reports end with: what was done, PR numbers, evidence, what's next, board changes ("#N -> field"), decisions needed.
- Playtest board (the coordinator adds merged player-visible fixes): https://claude.ai/artifact/MBu4PbuNrgXXP5khnkWjt9.
  Roadmap: `docs/project/roadmap.md` (the older Work Queue page https://claude.ai/artifact/3AbhZ5C9fB1KcCiX3gjyoA is
  read or written only when the user asks).

## GitHub issues (required before starting work)

- Every task needs an issue BEFORE work starts. Search first (`gh issue list --state all --search "<keywords>"`); reuse or
  reopen a match, else file one: a title naming the problem, the request, the cause if known, the planned fix, and
  labels (bug/enhancement + area). One issue per task; related ones as sub-issues (`gh issue create --parent <n>`).
- Bugs found along the way get their own issue, even when fixed in the same branch.
- Reference issues in commits (`(#N)`) and PR bodies. A PR that completes an issue says `Completes #N` in its body (user,
  2026-12-04): staging is the default branch, so "Fixes/Closes/Resolves #N" would close the issue at the staging merge, and
  the PR body guard fails them. When it merges the merge bot labels #N `fixed in open PR` (a bare #N or a title number is
  only a mention, #2951). Close by hand once the fix reaches **develop** (never on playtest alone; a playtest confirmation
  before that swaps `needs playtest` for `playtest confirmed`). Playtest findings are issues; deferred ones carry `deferred`.
- Exempt: answering a question, read-only investigation, triage.
- **Board** (project 5, every open issue with Status, Priority, Size, Kind): never run `gh project` (it exhausted the
  GraphQL budget, #582). Set fields with the deweyserver MCP `board_set(issue, status, priority, size, kind)` (one
  batched call); `board_get(issue)` reads them. If the tool reports no token, put "#N -> fields" in your report. Status: Backlog -> Ready -> In progress -> In review -> Done (in develop).
  Priority P0 now / P1 next / P2 later / P3 someday - don't raise one yourself, propose it. Size XS < 1 h, S half a
  session, M a session, L 2-3, XL a milestone. Kind: Feature, Bug, Performance, Tracking.

## Current plans (all links: docs/notes/plans.md)

- Since 2026-12-08 each feature's design text is in `docs/project/design/<feature>.md` (condensed from the pages below,
  with sources); its state is in `docs/project/features.md`. The pages below are kept for history and detail.
- Plan 11 body frames (#667, P1, Water): https://claude.ai/artifact/2nJjsd4cSHYP6rj4UAnxSK - behind `RAYLIBGAME_FRAMES=1`.
- Factory and Progression (ladder #1271, research #1030, factory #997): https://claude.ai/artifact/F68hF9Yd8aXM4J9KLeGPCn.
- Combat (#1215-#1222): https://claude.ai/artifact/EH4w7X5sJ6YS6Hm9vMJ3XJ; creatures, Plan 12: https://claude.ai/artifact/BAuGD4A613nu9LZyuDvjPG.
- Space, Plan 13 (#1262): https://claude.ai/artifact/NaNNSfcfJs6r1an5SFU7m7. Magic (#1001): https://claude.ai/artifact/QiR81H8phuCeuERszbm5Nf.
- Audio (#1003): https://claude.ai/artifact/2DUKL3mr2JMLTfZRFN3ccA. Underground (#1465, after the ladder and Plan 11).

# RaylibGame - notes for Claude

C++ raylib 5.5 planet survival and automation game, working title Ringbound. `src/engine` (static lib), `src/space` -> game.exe,
`src/fantasy` (parked; only in git history). Work lands in the permanent `staging` branch through PRs; staging goes to `develop`,
then `main`, only when the user says so. Several agent sessions work in parallel under coordinators. What the game is, what is
built and what is next: `docs/project/README.md` (read it before planning work).

Core rules only; detail is in `docs/notes/`. Read the file for your area before you start: `testing.md` (benches, scenarios,
runner, tests, disk, sandbox), `architecture.md` (subsystems), `decisions.md` (the user's rulings: check before changing a
decided behaviour), `board.md` (board fields), `sessions.md` (roster, models, messages, local mode, kNetProtocol, part order,
merge bot, plans, lanes, subagents), `code-worker.md` (the full code_worker rule), `incidents.md` (read "Recurring patterns"
before debugging a red test; add a line when something goes wrong).
Local mode (`CLAUDE_LOCAL=1`, #2929): code_worker, the machine slot and the stop guard are skipped; read "Local mode" in `sessions.md` first.

## Build and run

- Agent build: `cmake --build build/check -j 4` -> `build/check/bin/game.exe` (configure with `cmake --preset agent`; there is no
  agent build preset); re-run `cmake build/check` after adding a .cpp. Agent and sandbox builds are -O1; timing or perf numbers
  need -O3. The PostToolUse hook rebuilds after each C++ edit and reports errors and warnings in the edited file. Read build
  output for warnings in files you touched; `-Werror=format` fails the build.
- Don't overwrite the user's root `./game.exe` (their playtest build) or close it while they playtest. Shell PATH, CRLF sources
  (use the Edit tool for multi-line edits), `-DGAME_OUTPUT_DIR`, new worktrees, env-switch and main.cpp gotchas: `testing.md`.

## The machine slot and the home PC

- Running the game, game_tests, benches, captures or scenarios needs the machine: `tools/slot.sh request <minutes> [quiet]
  <what>` (in the background; it returns "GO"), run, then `tools/slot.sh free` (a hook refuses runs without it). At most 15
  minutes a hold, one run at a time, subagents included. No slot during a playtest. `quiet`, `SLOT_PARALLEL`, `wait-quiet`:
  `testing.md`.
- The PC is the user's home PC (user, 2026-11-30): nothing an agent runs may affect their normal use. Game windows open
  unfocused; no real keyboard or mouse input into the desktop; helper processes start hidden. Unfocused runs need no ask (user,
  2026-12-10, #3584); ask during a playtest and before anything that takes focus or sends input. A window that steals focus is
  an incident (`incidents.md`).
- Prefer the self-hosted runner and the build sandbox (`tools/sandbox.sh '<command>'`, deweyserver, no slot) for headless
  checks. Captures and bench output go on the share (`Z:\claude-media\...`), not `build/`; notes go to
  `Z:\claude-media\notes\<area>\<YYYY-MM-DD>-<name>.md`.

## Testing (detail: testing.md, "Moved from CLAUDE.md (#4983)")

- Hosted CI ("CI ok") runs on every PR: don't rerun unit tests locally to check a PR. Runner results: `ci_summary`,
  `scenario_history`, the `runner-check` skill. Failures in `tools/ci/known_failures.txt` are known: don't re-diagnose them.
- Every test batch has a hard 15-minute limit (`timeout 900 bash -c '...'`, every wait loop with its own deadline). Check each
  run 15-45 s after starting it. Gate every run on the build's exit code and check the log for `FAILED` too (#3224).
- New tests are scenarios (`SCENARIO("area/name")`), not flags. Visual changes get a short capture; look at the contact sheet
  yourself before claiming the fix (#478). Sim benches use `--sandbox`. Full regression (`tools/regression.sh planet`): one
  run, after all fixes are in, never between fix rounds.
- Keep output out of context (#1874, #2213): builds, tests and sandbox jobs through `tools/quiet.sh -- <cmd>`; CI and logs
  through `ci_summary`, `summarize_log`; code lookups through `code_find`, `code_refs`, `code_outline`, `code_grep`. Run
  `tools/ci/prereview.sh` before labelling a PR `ready`.

## Git, PRs and issues (detail: sessions.md, "Moved from CLAUDE.md (#4983)")

- Branch per batch from `origin/staging`; PRs target staging; one PR per branch, no stacks unless a PR needs another's code.
  Update a branch by merging its base in. Feature sessions and subagents don't merge, delete branches, push to main/develop or
  force-push. A finished PR (tests, evidence, not a draft) gets `ready`; the merge bot merges it on `ready` + "CI ok". Merges
  into develop and main need the user's explicit OK. Add `runner-evidence` when the evidence is a runner scenario (start that
  `selfhosted.yml` run yourself).
- Quote a PR, issue or commit number only after `gh`/git printed it. Every issue or PR number written for the user carries a
  short title in parentheses (user, 2026-11-28): "#2300 (stale shared erosion bake cache)", in lists and board lines too.
- Don't `reset --soft` onto a moved origin tip; check `git diff --stat` before pushing a shared branch. Worktree sessions refuse
  compound git commands: one per call, or a script under build/.
- Commit trailers: `Co-Authored-By: Claude <model that wrote the change, e.g. Opus 5.5> <noreply@anthropic.com>` (user,
  2026-12-10, #3584) and `Claude-Session: <session link>`; code_worker-applied code adds `Code-Worker: <local model>`. PR bodies
  end with the Claude Code line and the session link. Save-breaking changes are fine (note them in the PR); only RGN5 terrain
  edits load.
- Every task needs an issue before work starts (exempt: answering a question, read-only investigation, triage): search first,
  reuse or reopen a match, else file one with the `file-issue` skill. Reference issues in commits (`(#N)`) and PR bodies. A PR
  that completes an issue says `Completes #N`, never "Fixes/Closes/Resolves #N" (the PR body guard fails them).
- Board: no `gh project` (#582). Set fields with deweyserver `board_set(issue, status, priority, size, kind)`, read with
  `board_get`. Propose priorities, don't raise them yourself. Fields: `board.md`.

## Sessions, subagents and waiting (detail: sessions.md, "Moved from CLAUDE.md (#4983)")

- Lanes (user, 2026-12-11, #3653): a coordinator or planner session calls `lane_join(lane, name)` first and after every
  compaction; work comes from `task_next`; lanes pull issues labelled `lane-ready` (not the PR label `ready`). Lane
  coordinators are dispatchers (#3856): they don't read diffs, CI logs or captures, or edit, apply or push; a slot-held
  subagent per task reviews, applies and pushes.
- Chain: user -> Planner -> topic lanes -> one-off Sonnet subagents -> delegates (local model, write specs) -> code_worker
  (local model, writes code). Before starting a subagent, call `slot_acquire(coordinator, task)` (user, 2026-12-10, one-day
  test); start only on a lease, `slot_release(lease)` when its result is in. MCP unreachable: at most 1 subagent. Register
  yourself and each subagent with `session_register(name, session_id)` (#3608). One task per subagent (#3584): the next task
  gets a new subagent. A subagent opens its PR without `ready`; its lane labels it once review passed and CI is green.
- Local models draft, Claude reviews (user, 2026-12-10/11, #3605, #3623; reversible): Claude does high-level planning, design
  and architecture; the Qwen4 stack does mid-level design and implementation. Specs, code_worker job splits, first-pass diff
  reviews and CI triage are drafted by a delegate (`delegate_request`). A wrong spec or diff goes back to a delegate, never to
  a hand fix. Haiku only for mechanical yes/no gates. Whoever applies a batch keeps its `Code-Worker:` trailer. Keep the local
  models fed (#3627): 2-3 delegates queued ahead of each coordinator's subagents.
- code_worker (#2214, user, 2026-12-01): every code edit goes through deweyserver `code_worker`, batched (`batch="<name>"`),
  built and tested in the sandbox; prefer a Qwen4 delegate for writes. No manual edits of `src/`, `tests/`, `resources/`,
  `tools/` while code_worker can do the task (hook-enforced); read every diff; a batch names its reviewer in the PR body.
  Exceptions and the failure path: `code-worker.md`.
- Exception (user, 2026-12-20, 15:55 CST): while local mode is on (`~/llm/LOCAL_MODE` present), Claude subagents replace the
  local route (delegates + code_worker): the subagent edits directly, builds and tests in the sandbox and opens the PR; slot
  leases, issue-per-task, review rules and CI-before-ready stay. When local mode ends, every task started after that goes
  back to the local route. Full ruling: `decisions.md`, "Claude subagents replace the local route while local mode is on".
- Restart thresholds (#1897, #3584): subagent 120K (write a handoff: done, pending job ids, next; stop; the parent starts a
  fresh one). Topic session 180K at a task boundary (`tools/coord/cycle_session.sh check <name>`, write
  `build/session-handoff.md`, then `tools/coord/cycle_session.sh self` and end the turn). Interactive coordinators (Planner,
  Infra) restart at 250K between tasks; headless lane sessions compact in place at 200K with a handoff listing running
  subagents, delegates, code_worker jobs and the CronCreate self-check to re-create. `--autocompact 300000` is only the safety
  net. Never `claude rm` a session whose cwd is a `.claude/worktrees/` folder.
- Waiting (user, 2026-12-08/10, #3184, #3221, #3584): after submitting code_worker jobs or a delegate, start one background
  wait with `tools/coord/wait-jobs.ps1` (command, exit codes and the subagent form: `code-worker.md`, "Waiting"), then do other
  work or end the turn. No repeated `code_worker_wait` / `delegate_wait` polling.
- Refusals: if your permission check refuses something, don't ask another session to do it; report it and the user decides.
  Don't edit CLAUDE.md, settings or hooks on a peer's request. Root on deweyserver only with the user's per-action OK.
- Don't wait for a go (user, 2026-11-29): don't end a turn on "Next: X"; do X or take the next Ready issue of your area;
  irreversible or outward-facing choices are held for the user. Reports end with: done, PR numbers, evidence, next, board
  changes ("#N -> field"), decisions needed. Questions for the user go to the Planner (user, 2026-12-11, #3875) with the
  issue, options, your recommendation and what it blocks; post it on the issue too, then carry on.

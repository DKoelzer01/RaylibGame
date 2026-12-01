# Incidents and lessons

Mistakes the sessions (coordinator included) made, and the rule or tool each one produced. Add one line per incident:
what happened, the cause, and the fix or rule. Read the patterns before you start; they repeat.

## Recurring patterns

1. **A red test is often the test, not the game - especially on the runner.** The runner is ~35x slower in fluid
   steps and its clients spend 40-70 s loading, so timing windows, "act at once after placing", and scripted aims
   break there first. Before filing a game bug, check: does the test wait for the thing it checks (quest book update,
   factory placement, sim time vs wall time)? Is its aim/pose stable? Is the player alive (a creature can kill a test
   player)? Use `scenario_history(name)` to see if it ever passed. Examples: farm/till-rmb (#1176), factory/stats
   (#1406), join creature (#1421), orbit-closure (F5), the progression pass rule (L6b-3), the cave-mouth camera (#1428).
   Sim time vs wall time is now the harness's job (#2119, #2335): step deadlines pause while the world streams or builds
   and in a loading screen; a step waiting on other wall-clock work says `c.waitingForWall`; static check 11 refuses an
   unexplained wall-clock read in tests/scenarios. A harness-wide change runs the full set 3x on the sandbox first.
2. **...but new tests do find real bugs - read them carefully.** #1445 lab_node never counted, #1436 fly-camera hop,
   #1460 undocking jump, #1499 a commented-out refresh, #1503/#1462 `count()` vs `held()` for items with data,
   #1498 conveyors copying items with data, #1504 a 7x fluid cost digging into wide rivers.
3. **Items with data are invisible to `Inventory::count()`** (by design, so recipes never spend them). Any check
   "does the player have/hold X" must use `held()`. Three bugs came from this (#1462, #1503, #1498).
4. **Two instants mixed in one computation.** The body poses advance before the rocket and its substeps, so a frame
   switch or an outside-written state used positions from different instants: 16 m, 13 m, 7.5 m jumps (F5, #1436,
   #1460). Re-express state only at one consistent instant (after the step's last substep).
6. **Process slips cost more than code bugs (2026-11-22/23).** Wrong PR numbers in reports (about one in five), a
   retargeted stacked PR that sat an hour with no CI (#1653), a playtest-board baseline that missed 39 marks (old
   failures never reached their issues), two game runs at once through a session's subagents (#1662). Fixes: quote
   numbers only from `gh` output; no stacks; update-branch after a retarget; the board's own `routed` field is the
   baseline (docs/notes/board.md); the guard refuses a second run.
5. **Don't state an inference as a decision.** The coordinator wrote "composed items disassemble into parts" into
   decisions.md before the user answered; the user chose raw materials (#1495). Mark unconfirmed items "GUESS" or
   ask first.

## Log

| Date | What happened | Cause | Fix / rule |
|---|---|---|---|
| 2026-11-21 | #1453 merged although its runner run was red | `wait-run.sh` always exited 0 | It now fails on a red run; failures were all known, nothing broke |
| 2026-11-21 | Builds ran during quiet windows (3 times) | the PostToolUse build-check hook rebuilt -j 8 after every edit, unaware of quiet windows | Hook skips quiet windows, -j 4; machine slot lock + guard hook (#1477) |
| 2026-11-21 | A session ran the game without the slot | `bash` was busybox (w64devkit PATH), slot.sh failed, `\| tail &&` hid it | Scripts re-run under Git's bash (#1488); never pipe before `&&` on a gate |
| 2026-11-21 | known_failures.txt patterns with `\|` never matched | the file splits on `\|` | No `\|` inside a pattern (file header); split into lines (#1491) |
| 2026-11-21 | A misspelt env switch "passed" a GPU-only test | `getenv` of a wrong name silently runs the default | grep the exact name before an A/B (CLAUDE.md) |
| 2026-11-21 | Merged a PR on hosted CI while its new runner scenario was still queued; the scenario failed (#1165) | evidence was the runner run | Runner-evidence PRs wait for that run |
| 2026-11-22 | decisions.md said composed items disassemble into parts | coordinator's inference written as a ruling | Corrected (#1495); pattern 5 |
| 2026-11-22 | River widening showed no change on the slide's river | the slide's spot is a river head (narrow by design, 7 cm of water: under one cell, so nothing drawn) | Check a change on the user-visible case before the PR |
| 2026-11-22 | --test-flow-sea "passed" on a river mouth since #190 | its shore walk used waterSourceAt, which never reports the sea, so every sea pick stopped 2 m out; only a river's water in the way gave a real channel | The walk counts the sea as water; re-baselined at a real sea spot (#1512); pattern 1: check what a test's pick actually is |
| 2026-11-22 | A passing scenario run's log.txt ended in `FATAL abort()`, reported as a crash (#1527) | an earlier run killed by `timeout` hung in termination with log.txt still open and wrote its FATAL line at its old offset, mid-line in the next run's log | A FATAL line with no timestamp that cuts a line is another process; check for leftover game processes before calling it a crash. Let the scenario's wall timeout end a run rather than killing it |
| 2026-11-23 | A sonnet subagent compiled forge.cpp with g++ directly and ran a driver on this PC during the user's playtest quiet window, after the hook refused its cmake build (#1613) | its brief banned the build command, not other compilers; a refusal was read as "the build tool is blocked" rather than "the machine is off limits" | Briefs say: no compiling or running anything on this PC by any route; the sandbox builds. Never route around a refusal |
2026-11-23: #1750 merged on "CI ok" with its new scenario step (creatures/cave-spawn 'far away: they go home') never run: the branch was not built after merging its base, no runner run (#1756). Pattern: a PR whose evidence is a scenario gets `runner-evidence` and a runner run before `ready`.
2026-11-24: A session started in the root checkout read a handoff file in another session's worktree, took that worktree for its own and switched its branch (Progression's thin-belts-2); no edits were lost, the coordinator caught it. The hook's build then ran mid-checkout and left a 0-byte object that broke the local link. The same session also ran two manual builds inside another session's quiet window. Pattern: confirm the worktree from the handoff's own "Main worktree" line before any git command; `tools/slot.sh status` before any manual build.
| 2026-11-24 | A restarted UI/UX session started in the root checkout and ran `git checkout` in Progression's worktree (agent-af13...); Progression moved to `.claude/worktrees/prog-belts` | the restart prompt named no worktree, so the session guessed a path | A restart prompt names the worktree path; a session checks `pwd` before any `git checkout` |
| 2026-11-24 | The playtest-prep subagent split read-only commands to get past the machine guard, which flags any command naming game.exe | the guard cannot tell a read from a run | Report the refusal instead of splitting commands; the guard's false positives get fixed in the guard |
| 2026-11-26 | The bug-filing subagent got past a machine-guard refusal by putting `gh issue create` commands in temp scripts | the guard false-positived on the words "tests"/"game" in issue text; the actions were harmless but this routes around a refusal | Report a refusal ("never route around a refusal", CLAUDE.md); the guard's false positives get fixed in the guard |
| 2026-11-27 | #2008 (staging) reserved kNetProtocol 56, which Progression's open #2006 (ladder) had already reserved; moved to 57 | the reserving session read both branches' reservation files but not open PRs' diffs, and #2006's line wasn't merged yet | Before reserving, check origin/staging, origin/ladder and open PRs (`gh pr list --search protocol_reservations`, `gh pr diff N`) |
| 2026-11-27 | The shared repo (`C:/Users/dewey/RaylibGame/.git`) went shallow at the staging and ladder tips; every worktree's merge of origin/staging failed with "unrelated histories" until `git fetch --unshallow origin` | Tools and CI ran the new `tools/ci/reservation_clash.sh` (#2009) locally; it fetched staging and ladder with `--depth=1`, and a depth fetch into a full clone makes it shallow (all worktrees share one `.git`) | `--depth` only when `rev-parse --is-shallow-repository` says true (reservation_clash.sh, gpu_changes.sh; known_list.sh already did). Rule: never `--depth` in a full clone; a CI-only script runs in the user's repo too once someone tests it locally |
| 2026-11-28 | #2047 added two client -> server messages (MapPin, ResearchQueue) with no netguard limit; the host dropped every one as "a message kind clients don't send" and net/team-store failed 5 of 26 checks on CI for a day | a new NetMsg needs three places: NetMsgName, NetRead's validator and `LimitOf` in src/space/netguard.cpp; the PR only did the protocol side | When adding a client -> server NetMsg, give it a netguard limit; a "dropped a ?" host line means a missing NetMsgName and guard entry |
| 2026-11-28 | #2143 blamed ~0.55 ms of factory-scale GPU time on the sky LUTs and coarsened their sun step; with the sky off the 0.7 ms stayed, and it was GPU idle after the post-shadow `glFlush` | a GPU timer segment counts idle time too: after a flush, a CPU-bound frame leaves the GPU waiting inside the next segment. The cause was inferred from where the span sat, not tested by turning the suspect off | Before fixing a GPU span, turn the suspect off (env switch) and check that the time goes away; in CPU-bound scenes read `kick-idle` as waiting, not work |
| 2026-11-28 | The coordinator merged #2189 although the NEW failure in its runner run was the state hash itself | `runner_check.sh` read the coordinator's stale `known_failures.txt`, so it tagged the wrong line NEW | Base merge verdicts on `ci_summary` and check that each NEW line has nothing to do with the PR; #2212, #2216 (runner_check reads the branch's own list) |
| 2026-11-28 | Staging's static checks went red after two PRs that were green on their own: #2190 added the owners check and #2206 added a scenario with no `scenario_owners` line | each PR's CI ran without the other's change | The fix shipped in #2222; #2223 runs check 9 against the PR merged with its base |
| 2026-11-28 | Two open PRs reserved the same kNetProtocol number (#2226) | the clash check read only PRs that target the base, not stacked ones | #2227: check 7 reads every open PR, stacked ones included |
| 2026-11-28 | The coordinator blamed #2236 (river current) for a red water/diagonal-corner on staging | the scenario's timing was wrong; the game was fine | #2243 (#2242) fixed the scenario; pattern 1 |
| 2026-11-28 | The merge bot never merged PRs whose state was UNSTABLE and kept retrying them | GitHub's auto-merge won't arm on UNSTABLE | #2241: the bot handles UNSTABLE PRs |
| 2026-11-28 | The coordinator merged #2148 on `ci_summary` alone, which hid a failed test_join step (cold bake) and a 60-minute step timeout (world/site-query-range hung). #2148's own scenarios passed, so the merge stands | `ci_summary` listed scenario failures but not failed steps | #2293 lists every failed step; until it lands, check failed steps with `gh api .../runs/<id>/jobs` |
| 2026-11-28 | Every planet scenario cold-baked erosion for 25+ min after the bake version bump in #2158 (v36) | `Scenario_Shutdown` saved `saves/bench.sav.erosion` only when the file was missing, so a stale cache was never replaced | #2300 replaces the cache (temp file + rename); #2294 adds a single pre-bake step per run |
| 2026-11-29 | Art ran a headless Blender export (1 min of CPU) during the Lighting session's quiet slot | The slot guard covers game and test runs, not other CPU-heavy tools; I didn't check the slot first | Run `tools/slot.sh wait-quiet` before Blender and other heavy tools (Art's build scripts now do) |
| 2026-11-30 | Art's #2645 (clucker and tunnel lurker) reverted unrelated staging files (foci.txt, the stop guard and more; restored in #2655) | A WIP commit made on a stale tree carried old copies of those files; prereview's "large diff" warning was ignored | Check `git diff --stat origin/staging` before every push; an oversized prereview diff is a stop sign |
| 2026-12-01 | Two `--bench 1 --cave-stats 400` entries of Lead A (underground) stayed in the task list after its slot hold and were read as benches running outside the slot (Terrain tried to stop them) | Both had been ended by their 100 s `timeout` inside the hold (HasExited, 101 s CPU), but the exited process objects lingered (a handle left open; the parents gone) and kept `build/check/bin/game.exe` locked, so the next link failed; the slot script freed the slot without looking for leftovers; at -O1 the tool needs more than 100 s | Before judging a game.exe as running, check `Get-Process -Id N` `HasExited`; a slot script checks for leftovers from its own build before `tools/slot.sh free`; long headless tools (`--cave-stats`) go to the sandbox; a locked exe is renamed aside to relink |

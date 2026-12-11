# AI playtesters

State: Building (features.md, 2026-12-08). Area: tools-and-ci. Priority: P0 (board, 2026-12-07).
Flag: - (the policy is picked with `RAYLIBGAME_PLAYTEST_POLICY`; hidden window with `RAYLIBGAME_BENCH_HIDDEN`).
Tracking: #3086 (AI playtesters), #3096 (parser, observation text, JSON), #3097 (observation collector, craft and
machine verbs), #3098 (goto, gather, mine), #3099 (loop, scripted policy, stall detector, report), #3100 (hidden bench
window), #3101 (curl transport, replay and LLM policies).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- #3086 (AI playtesters) issue body and comments (user ruling 2026-12-07, plan summary, Q1-Q8 and answers)
- #3096-#3101 issue titles, states and bodies
- #3142 (decisions: AI playtester rulings), merged to staging 2026-12-08
- docs/notes/decisions.md, "AI playtesters" and "Vision and project source of truth"
- staging code (commit 770d59b8): src/space/pt*.cpp, tests/scenarios/playtest_*.cpp, harness_hidden_window.cpp

## What it is
Agents play Ringbound through the scenario harness and report where progression stalls, which UI confuses them and
how many player-minutes each milestone takes (the numbers #1694, the progression walkthrough, wants), measured again
every time the ladder changes. The idea comes from Anthropic's Project EVE: a scaffold does the fast actions while a
model picks goals and keeps a handbook. It is development tooling and never ships. The user expects it to become the
backbone of humanoid brain logic later (decisions.md, 2026-12-08), and it is the small-scale pilot of the wider AI
overhaul (#3089): what it learns about prompt format, latency and model reliability feeds #3074 and #3087.

## Design
(source: #3086 comments; issue bodies; code on staging)

Shape:
- The driver is C++, run as a scenario. Three policies, picked with `RAYLIBGAME_PLAYTEST_POLICY`: `scripted` (no
  model), `replay` (canned replies) and `llm`.
- The brain is a local model: Qwen4 on Basalt through an OpenAI-compatible endpoint (the same kind code_worker uses).
  The first home is the RTX 5070 Basalt on the user's PC (4 slots, 262K context), free whenever the user is not on it.
  The server's Basalt (llm-small) belongs to code_worker.
- HTTP goes through system curl via popen, as bugreport.cpp does (src/space/ptllm.cpp).
- The model call blocks the frame, which freezes the game clock, so model latency costs no game time.
- Observation is text state, not pixels: `PtObs_Text` formats it in at most 2,800 characters.
- The prompt (`PtPrompt_Build`) carries the handbook, the recent turns and the observation text.

Macro-actions (verbs), parsed by ptparse:
- craft, equip, eat, read, note (with the composed-tool mapping), place, insert, take, use, wait (#3097).
- goto (travel charged by time), gather (real `Act::Primary` input), mine (oracle find plus charged strokes) (#3098).
- note appends a line to the handbook; the handbook holds at most 40 lines (`handbook_full` after that).

Stall detector, six rules checked each turn, first match wins (src/space/ptstall.cpp):
1. `died`: the newest turn ended in death.
2. `bad_reply`: the newest three replies did not parse.
3. `repeat_fail`: three straight failed turns with the same verb and the same non-empty error code.
4. `loop`: the last eight turns share one inventory and verb plus code cycle with period 2 or 4.
5. `idle`: the last ten turns kept the same inventory and the same position.
6. `no_progress`: tasks done and task progress unchanged for 40 turns, or for 20 game minutes (1,200 s).

Report, written per run into one folder: `report.md`, `milestones.csv`, `turns.jsonl`, `stalls.md`, `handbook.md`.
The report includes timing percentiles and labels every shortcut it used (charged travel, the ore oracle, assists).

Milestones: M1a tier 0 with the scripted policy on the runner, no model; M1b tier 0 with Qwen4; M1c tier 1. The first
model milestone is tier 0-1 from a fresh world. Chunk 15 (the first real runs) measures VRAM and tries a per-request
reasoning effort.

## Decisions
- 2026-12-07 21:07 (user, #3086): the playtester issues are top priority as a step in continuous refinement of the
  game; #3086 to P0, Ready, size L. The other AI-overhaul issues (#3074, #3075, #3087, #3089) to P1.
- 2026-12-08 01:18 (user, #3086 Q1-Q8; decisions.md "AI playtesters"):
  - Q1: long runs get a slot kind `playtester`, up to 3 h, only while the user is away, started by
    `tools/playtest.sh`, which stops the game the moment the slot is asked back for a user playtest (an exception to
    the 15-minute hold, as the regression has).
  - Q2: M1b runs the game on the PC beside Basalt in a hidden window; move to deweyserver if VRAM is short.
  - Q3: M1 may charge travel by time and find clay and ore by oracle; the report labels both.
  - Q4: hunger and day/night stay on; hostile creatures off for tiers 0-1 if a switch exists, else on with deaths
    counted.
  - Q5: each run starts with a fresh handbook.
  - Q6: on a stall the scaffold may give the scripted next step (assist 2), counted and shown in the report.
  - Q8: Tools and CI owns `playtest/` and the `pt*` files; Progression reviews the factory verbs and the scripted
    recipe order.
  - Q7 (reasoning effort) was not asked. The coordinator took the plan's revertible recommendation: try a
    per-request `reasoning_effort: "low"` in chunk 15 and compare; the server default stays unchanged. This is not a
    user ruling.
- 2026-12-08 (user, decisions.md "Vision and project source of truth"): the playtesters are mainly tooling and will
  likely become the backbone of humanoid brain logic.

## Build status and steps
Issue states from gh api on 2026-12-08 (all still open); code from code_grep on staging 770d59b8.

| Step | Chunks | Issue | State |
|---|---|---|---|
| Action parser, observation text, JSON helpers | 1, 2, 12 | #3096 | open, label "fixed in open PR"; ptparse, ptobserve, ptjson on staging |
| Observation collector, craft and machine verbs | 3-5 | #3097 | open; ptaction and scenarios playtest/observe, act-craft, act-machine on staging |
| goto, gather, mine verbs | 6, 7 | #3098 | open; scenarios playtest/act-gather and act-mine not on staging |
| Loop, scripted tier-0 policy, stall detector, report (M1a) | 8-10 | #3099 | open; ptstall and ptreport on staging; scenario playtest/tier0-scripted not on staging |
| Hidden bench window on Windows | 11 | #3100 | open, label "fixed in open PR"; harness/hidden-window scenario on staging |
| curl transport, replay and LLM policies | 13, 14 | #3101 | open; ptllm.cpp (curl via popen) on staging; scenarios playtest/llm-fake and llm-replay-tier0 not on staging |
| First real runs with Qwen4 (M1b), VRAM and reasoning effort | 15 | - | not started (unknown beyond that) |
| Tier 1 (M1c) | - | - | not started |

code_worker work on these starts after the 22:00-06:00 Basalt block (#3086 comment).

## Open questions
- Whether a switch exists to turn hostile creatures off for tiers 0-1 (Q4 ruling depends on it). Not answered in the
  sources read.
- Whether the PC's 5070 has enough VRAM for the game and Basalt together; chunk 15 measures it (Q2).
- Which reasoning effort works best; to be compared in chunk 15 (Q7, not asked of the user).

## Not reached
- The plan-and-split page `Z:\claude-media\notes\ai\2026-12-07-3086-ai-playtester-plan.md`: share notes are not
  readable from here. The chunk list above is rebuilt from the issues and comments, so chunk details may be missing.
- Research note `Z:\claude-media\notes\research\2026-12-07-llm-npc-minds.md` (section "Follow-up 2"): not readable.

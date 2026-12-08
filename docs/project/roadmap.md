# Roadmap

What to work on now, next and later. Built 2026-12-08 from the knowledge store (the area `*.state` cards, `kb_index`),
checked against staging code (770d59b, the #3139 merge) and GitHub board 5 (`board_get`, read 2026-12-08 07:50 UTC).
The knowledge store is the current source (Dewey, 2026-12-08); where the board lags it is listed under "Board
corrections" at the end. The state cards are dated 2026-12-04, so a line here that rests on one says so; where the code
has moved past a card, the code is used and the card is queued for a correction.

Rule for this file: a PR that starts, finishes or re-prioritises a line here updates it in the same PR. Priorities are
Dewey's: a session proposes a change (questions.md), never raises one itself.

## Now (P0)

**AI playtesters, #3086 (agents play the game through the scenario harness and report stalls and minutes per
milestone).** Tooling, not a pillar; likely the base of humanoid brain logic later (Dewey, 2026-12-08). Q1-Q8 are
answered and recorded (#3142, decisions: AI playtester rulings). Plan: `Z:\claude-media\notes\ai\2026-12-07-3086-ai-playtester-plan.md`.
Milestones M1a (tier 0 scripted on the runner), M1b (tier 0 with the local model), M1c (tier 1).

| Issue | Chunks | Board |
|---|---|---|
| #3096 (action parser, observation text, JSON helpers) | 1, 2, 12 | In review |
| #3097 (observation collector, craft and machine verbs) | 3-5 | In progress |
| #3098 (goto, gather and mine verbs) | 6, 7 | In progress |
| #3099 (loop, scripted tier-0 policy, stall detector, report writer; M1a) | 8-10 | Ready |
| #3100 (hidden bench window on Windows) | 11 | In review |
| #3101 (curl transport, replay and LLM policies) | 13, 14 | In progress |

`RAYLIBGAME_PLAYTEST_POLICY` is not on staging yet (checked 770d59b).

## Next (P1)

**The local model stack in the game (pillar 9).** Must not block the local AI stack or the Basalt work (Dewey,
2026-12-08); that work belongs to the RaylibGame Local Work session and is not tracked here.
- #3104 (bespoke in-engine LLM inference runtime): Ready, XL. #3115 (step 0b: in-game interference probe) In progress;
  #3114 (step 0: measure llama.cpp beside the walk bench) Backlog; the later steps up to #3129 are designed.
- Studies, all Backlog: #3074 (a local LLM as the slow intent layer for NPCs), #3075 (trained neural policies as the
  creature behaviour backbone), #3087 (fine-tune a small game-specific model), #3089 (creature mind stack, tracking).

**Plan 11 body frames, #667** (In progress, XL; P1 since 2026-11-27). Frames are still off by default on staging
(`RAYLIBGAME_FRAMES=1` turns them on, src/engine/frames.cpp). F8a (default on) was approved 2026-11-27 and waits for the
coordinator's go after a playtest build (water.state, 2026-12-04). #2113 (F8b: delete the pre-frames paths) In progress;
#1412 (F4 cameras) and #1703 (rendering track, Lighting) open. Space steps 6-11 wait on frames.

**Surface terrain, #2516** (one cohesive model for cliffs, overhangs, rivers, lakes and waterfalls; In progress).
#2525 (river long profile) and #2526 step 5b (ponds as one rule, board In review) are on staging and on by default
(`RAYLIBGAME_RIVER_PROFILE`, `RAYLIBGAME_STILL_WATER`); terrain.state (2026-12-04) still calls them unmerged. Left:
#2526 5c, #2527 (cliff-band field), #2528 (alcove primitive); #2529 (delete option A and old river paths) is held for Dewey.

**Water bugs.** #968 (CPU and GPU fluid paths diverge on a released reach) Ready; #1504 (a dig into a wide river never
settles) In progress. Neither was in features.md before this roadmap.

## Later (P2) and unprioritised work in flight

- **Spells, #2578** (UI/UX): phase 4 is in flight. On staging: #2921 (starter wand quest), #2923 (hold to cast), the
  #2918 aim preview (`SpellWorld_AimCtx`), undo in the editor. Open: #2916 (phase 3D conditions; PR labelled ready),
  #2917 (editor polish beyond undo), #2919 (scroll item), #2920 (team spellbook; waits on Dewey), #2922 (focus-book
  sweep), #2782 (spell looks). No ritual system yet. Board has no priority on #2578.
- **Magic graphics, #2769** (Lighting): #2771, #2772, #2774, #2868 open; many GUESS values wait on #2479.
- **Space, Plan 13:** #1273 (star as a body) In review; #1275 (stations v2) and #1276 (Luna as a destination) In
  progress; #1278-#1284 Backlog.
- **Progression:** #1694 (progression walkthrough; the AI playtester will measure it) In review; #997 (distant-factory
  summary sim), #1763, #1402; bugs #3001, #3004, #3005; old conveyors do not auto-convert yet.
- **Magic design, #1001** (In progress): pass 2 answers wait on Dewey (questions.md).
- **Art, #2450** (tracking, Backlog): the Art session is paused since 2026-12-01; #2559, #2685, #2454 open; #2456
  and #1996 wait on Dewey.
- **Tools and CI:** runner load (#2706), merge bot issues (#2542, #2241, #2332), the editor #2455 (design only).

## Designed, not started

#3114-#3129 (runtime steps), #2527, #2528, overhangs #999 (#1231, #1232), underground structures #1468, Space steps
#1278-#1284.

## Not designed yet

#3134 (proximity voice chat), #3135 (talk to NPCs by voice), NPC dialogue (#3136 research done; #3140 runtime
responsiveness filed).

## Board corrections (the knowledge store or the code is ahead of board 5)

Not applied: listed for Dewey (questions.md).
- #2578 (spell grammar): board Backlog, no priority; ui-ux.state calls it the area's main work with phases 1-4 on
  staging. Proposed: Status In progress.
- #2769 (magic graphics tracking): board Backlog; lighting.state calls it in progress with most effects on staging.
  Proposed: Status In progress.

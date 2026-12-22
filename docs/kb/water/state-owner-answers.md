---
id: water.state-owner-answers
title: The Water session's answers to the open questions of the card extraction (2026-12-04)
kind: state
area: water
topics: [status, open-problems, decisions]
sources: ["#2986", "#667", "#968", "#2205", "#2040", "#1504", "#2631", "#333", "#2436", "#1469", "#2760", "#3625", "#3071", "PR #3069", "PR #4310", "decisions.md 2026-12-08", "Z:/claude-media/notes/kb/2026-12-04-water-extraction-report.md", "Z:/claude-media/notes/water/2026-11-30-fluid-review.md"]
paths: [tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt]
confidence: session-claim
supersedes: []
verified: 2026-12-22 dd25b264 kbw-factcheck-5507
status: draft
---
The area owner's answers, rechecked on 2026-12-22. "Unknown" means nobody knows yet: do not write a spec that assumes an answer.

**Answered**
- Frames: on by default on staging (PR #4310), off by default on develop. `RAYLIBGAME_FRAMES=0` turns them off on
  staging. The PR says the default-on must not reach develop until the user has played with it. Removing the old paths is
  F8b (#2113); static check 4 watches the growth of `renderOrigin` uses.
- CPU against GPU: the GPU water sim is deleted (#4907); the CPU kernel is the only one (`water.cpu-only-fluid-sim`).
- Lava crust: Obsidian is the ruling, Basalt the placeholder; crude oil stays a raw item until Progression's refinery
  inputs are agreed (`water.decision-bucket-only`).
- Every lake is infinite and only ponds drain (user, decisions.md "Answers to the open questions", 2026-12-08, item 15;
  `water.deadend-drainable-lakes`). A finite reservoir per lake (#2526 design) would conflict: ask the user.
- #2760 (moving-brick films): the ground-only film lift is in `waterfield.cpp`; the issue is still open.
- The crust pass is scheduled by fluid ticks (#3625). The water remesh pacing uses the wall clock (`UpdateWater`):
  drawing only, intended.
- Mesher constants in fill units: rescale one at a time with captures (`water.gotcha-fill-unit-constants`).
- Multiplayer fluid (#333): the user ruled deterministic lockstep (2026-12-12); design in
  `docs/notes/water-lockstep-netcode-plan.md`. The server-streamed direction in `water.contract-multiplayer` is older.
- `Fluid::Ready()`: proposal in `water.contract-gameplay-queries`; not built.
- Legacy `--test-*` benches: kept only where an open issue cites them (`--test-dam` #2205, `--test-flow-sea` #1512,
  `--test-ride` / `--test-stand` / `--test-walk` for the frames comparisons on #667). Do not extend the others, write a
  scenario.
- `fluid/u-bend-pressure(-cpu)` in the nightly list: harmless leftovers. `docs/notes/architecture.md` still names
  `PlanetField::claimPond`, which is not in `src/`.

**Unknown (open issues; evidence so far)**
- #2205 (dam pool stands too high): an A/B on 2026-11-30 ruled out the channel fade (pool at 1.68 H with it on and
  off). The terrain then moved the bench site; PR #3069 (bench picks a closed valley) is not merged; #3071 (pool loses
  volume on the headless CPU kernel) is open. The issue thread's preferred next step is a small flume scenario.
- #2040 (Luna pour spreads further): cause unknown. The `fluid/luna-pour` directional check was dropped until it is
  fixed.
- #1504 (wide river dig never settles): the issue's 2026-11-22 measurement (`water/river-trench`) found a dig into a
  wide river cheap and settling; the slow case was `--test-flow-sea`'s river-to-sea diversion. The issue is still open
  with later ideas (refill-rate cap, awake-brick budget).
- #2631 (`fluid/flow` "the water went to sleep" fails or times out): open, listed in
  `tools/ci/nightly_scenarios.txt`; cause not found.

---
id: water.state-owner-answers
title: The Water session's answers to the open questions of the card extraction (2026-12-04)
kind: state
area: water
topics: [status, open-problems, decisions]
sources: ["#2986", "#667", "#968", "#2205", "#2040", "#1504", "#2631", "#333", "#2436", "#1469", "#2760", "Z:/claude-media/notes/kb/2026-12-04-water-extraction-report.md", "Z:/claude-media/notes/water/2026-11-30-fluid-review.md"]
paths: [tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt]
confidence: session-claim
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Answers of the area owner. "Unknown" means nobody knows yet: do not write a spec that assumes an answer.

**Answered**
- Frames default: on by default on staging (PR #4310); escape `RAYLIBGAME_FRAMES=0` turns frames off for one
  playtest. The default-on must not reach develop until the user has played with it. Which systems
  still read render-origin floats with frames on: not listed anywhere; F8b (#2113) and the renderOrigin ratchet
  (static check 4) are the count.
- CPU against GPU: moot since the GPU sim was deleted (12-19, #4907); the CPU kernel is the only one
  (`water.cpu-only-fluid-sim`).
- Lava crust: Obsidian is the ruling, Basalt the placeholder; oil becomes a bucket once Progression agrees
  (`water.decision-bucket-only`).
- Every lake infinite: deliberate (`water.deadend-drainable-lakes`); the user has not confirmed it.
- #2760 open with its gate on staging: correct, issues close in develop.
- `CrustLava` on the wall clock: a bug for repeatable tests (`water.gotcha-crust-lava-wall-clock`). The water
  remesh pacing on the wall clock is intended (drawing only).
- Mesher constants in fill units: not intended; rescale one at a time with captures
  (`water.gotcha-fill-unit-constants`).
- Multiplayer fluid: direction and recommendation in `water.contract-multiplayer`; no plan yet.
- `Fluid::Ready()`: proposal in `water.contract-gameplay-queries`; not built.
- Legacy `--test-*` benches: kept alive only where an open issue or `known_failures.txt` cites them (`--test-dam`
  #2205, `--test-flow-sea` #1512, `--test-ride` / `--test-stand` / `--test-walk` for the frames comparisons on #667).
  The others are unowned: do not extend them, write a scenario.
- `fluid/u-bend-pressure(-cpu)` in the nightly list and the stale comments (fluid.h, waterfield.h, `kSleepSteps`,
  `PressureOn`, fluids.txt, `claimPond` in architecture.md): harmless leftovers; a cleanup, not a behaviour question.

**Unknown (open issues; evidence so far)**
- #2205 (dam pool at 1.68 H): kernel or bench is not known. Ruled out: the channel fade. Next step: a 1D weir unit
  test on the DamBreak fixture against q = 1.705 H^1.5.
- #2040 (Luna pour spreads further): cause unknown; held volume is exact. Whether the pressure pass follows body
  gravity has not been checked.
- #1504 (wide river dig never settles): no agreed plan. Candidates: a refill cap on dug cells, an awake-brick budget
  per site, a smaller release radius. Needs a design comment on the issue before a spec.
- Thin sheets stalling under column flow, and whether that keeps `fluid/flow` awake on the runner (#2631): a
  hypothesis from reading. First step: a kernel unit test of a thin sheet on a slope.

Update 2026-12-10: the user did confirm "all lakes infinite now" (docs/notes/decisions.md, "Answers to the open questions",
2026-12-08 13:55 UTC, item 15). Wherever this card says the user has not confirmed it, read it as confirmed. A #2526 design
spike proposes one finite reservoir per lake; that conflicts with the ruling and is a question for the user, not a plan.

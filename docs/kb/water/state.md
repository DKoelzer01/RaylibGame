---
id: water.state
title: "Where water and body frames stand: open problems and known failures"
kind: state
area: water
topics: [status, open-problems]
sources: ["#968", "#1504", "#2205", "#2040", "#2631", "#2759", "#2760", "#333", "#1469", "#667", "#2113", "#2436", tools/ci/known_failures.txt, "Z:/claude-media/notes/water/2026-11-30-fluid-review.md", "C:/Users/dewey/RaylibGame-p10/build/session-handoff.md 2026-11-30"]
paths: [tools/ci/known_failures.txt]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Open at 2026-12-04 (issue states read 2026-12-04; the list ages, check `issue_get`):

**Simulation**
- #968 (CPU and GPU diverge on a released reach): moot - the GPU sim was deleted (ruling 2026-12-12, #4907); the
  issue is deferred, to close.
- #1504 (wide river dig never settles, ~7x step cost), P1.
- #2205 (dam bench fails on staging): pool at 1.68 H over the crest; the weir passes about half the expected discharge;
  cause unknown.
- #2040 (water poured on Luna spreads further than on Terra): unexplained.
- #2631 (fluid/flow "went to sleep" check fails on the runner, 5 of 20 pass).
- Review hypotheses, not confirmed (fluid review 2026-11-30): thin sheets stall under 2-3.5 cm with column flow and keep
  bricks awake; the face-mode levelling ignores dt; the sim clock falls behind wall time under load (catch-up cap 8).

**Drawing**
- #2759 (hex grid of caps on shallow water at LOD 1+): a hypothesis from reading, not confirmed by a capture.
- #2760 (film lift over still water): the `FilmOnGround` gate and its unit test are on staging, not yet in develop.
  The issue stays open until then (project rule) and until a capture or playtest confirms the symptom is gone.
- Mesher thresholds in fill units (`kShallow`, sheet tolerance, redraw 6 units) do not scale with the cell size (`water.water-mesh`).

**Features**
- Lava (#1469): bucket, spread and crust are in; heat damage from fluid lava and generated lava bodies are not. Kind 2
  `essence` is reserved: nothing pours it. The crust is painted Basalt as a placeholder; the ruling is Obsidian
  (`water.decision-bucket-only`). The crust pass runs on the wall clock (`water.gotcha-crust-lava-wall-clock`).
- Multiplayer fluid (#333): not started.
- `Fluid::Ready()` (#2436): not present.
- Fluid visuals (#643) and waterfalls: next after lava by the session's order (session claim).

**Body frames (#667)**
- On by default: F8a (#2114) landed the default-on change the user approved 2026-11-27
  (#667 comment); the escape is a value starting with `0` (`RAYLIBGAME_FRAMES=0`). It must not reach develop until
  the user has played with it. F8b (#2113, delete old paths) open; F4 cameras (#1412) open; rendering track #1703
  (Lighting).
- `frames/build-hold(-pose)` flaky ~10% (#1759) (unverified).

**Stale text to distrust:** the header comment of `src/engine/fluid.h` (1 m cells, 20 Hz, 512 m); "three passes" in the kernel headers; the "2 s" at `kSleepSteps` (it is ~1 s); "No bucket yet" on lava in fluids.txt;
`PlanetField::claimPond` in docs/notes/architecture.md; "CPU-only opt-in" at `PressureOn` in fluid.cpp;
`fluid/u-bend-pressure(-cpu)` in `tools/ci/nightly_scenarios.txt` (no such scenario on staging; the file calls them the former ladder's).

The owner's answers to the open questions of the first extraction: `water.state-owner-answers`.

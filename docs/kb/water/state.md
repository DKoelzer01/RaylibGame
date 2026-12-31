---
id: water.state
title: "Where water and body frames stand: open problems and known failures"
kind: state
area: water
topics: [status, open-problems]
sources: ["#968", "#1504", "#2205", "#3071", "#2040", "#2631", "#2759", "#2760", "#333", "#1469", "#2436", "#643", "#667", tools/ci/nightly_scenarios.txt, resources/data/fluids.txt, src/engine/frames.cpp, src/engine/waterfield.cpp, "decisions.md 2026-12-22", "decisions.md 2026-12-24"]
paths: [tools/ci/nightly_scenarios.txt, resources/data/fluids.txt, src/engine/frames.cpp, src/engine/waterfield.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
**Going forward (user, 2026-12-25):** the S0 hybrid (2D shallow water + 3D voxel cells) replaces the brick water, which stays the default until then (`s0world::kNewWorldS0` is off). Build no new feature on the old water. The items below are about today's code.
Rulings: docs/notes/decisions.md "S0 water becomes the default early" and "S0 is tested without the old water".

Issue states read 2026-12-22; the list ages, check `issue_get`.

**Simulation**
- #968 (CPU and GPU diverge on a released reach): open but deferred; the GPU sim is deleted (#4907), so it is moot.
- #1504 (wide river dig never settles): open. A 2026-11-22 measurement found a dig into a wide river cheap and settling;
  the slow `--test-flow-sea` case links a river mouth to the sea.
- #2205 (dam bench fails on staging): open. #3071: a dam pool loses about 75% of its volume on the CPU kernel, open.
- #2040 (water poured on Luna leaves the spot faster than on Terra): open; 2026-12-22: 0.089 vs 1.158 m^3 near the pour
  after 1 s.
- #2631 (`fluid/flow` "the water went to sleep"): open, quarantined to the full tier.

**Drawing**
- #2759 (hex grid of caps on shallow water at LOD 1+): open.
- #2760 (film lift over still water): the `FilmOnGround` gate and its test are in staging and develop; issue still open.
- Mesher thresholds in fill units (`kShallow`, sheet tolerance, redraw at 6 units) do not scale with the cell size
  (`water.water-mesh`).

**Features**
- Lava (#1469): bucket, spread and crust are in; heat damage from fluid lava and generated lava bodies are not. Kind
  `essence` is reserved: nothing pours it. The crust paints Basalt; the ruling is Obsidian (`water.decision-bucket-only`).
  The crust pass runs every 20 fluid ticks (`CrustLava`), not on the wall clock.
- Multiplayer fluid (#333): open; the user ruled deterministic lockstep (2026-12-12).
- `Fluid::Ready()` (#2436): not present.
- Fluid visuals (#643): open.

**Body frames (#667)**
- On by default on staging (#2114); a `RAYLIBGAME_FRAMES` value starting with `0` turns them off. Develop still has them
  off by default. F8b (#2113, delete old paths), F4 cameras (#1412) and the rendering track (#1703) are open.

**Stale text to distrust:** "No bucket yet" on lava in fluids.txt; `PlanetField::claimPond` in
docs/notes/architecture.md; "CPU-only opt-in" at `PressureOn` in fluid.cpp; `fluid/u-bend-pressure(-cpu)` in
`tools/ci/nightly_scenarios.txt` (no such scenario on staging).

The owner's answers to the first extraction's open questions: `water.state-owner-answers`.

---
id: art.test-map-scenarios
title: "The visual/art-* scenarios: what they check and where they run"
kind: test-map
area: art
topics: [tests, scenarios, visual, baselines, runner]
sources: [.github/workflows/selfhosted.yml, tests/scenarios/visual_art_part_tiles.cpp, tests/scenarios/visual_art_anvil.cpp, tests/scenarios/visual_machine_states.cpp, tests/scenarios/visual_art_ranged.cpp, tests/scenarios/visual_art_rocket_flight.cpp, src/space/scenario.cpp:CompareShot, docs/notes/testing.md, "#2663", "scenario_history 2026-12-04", tests/scenarios/art_inventory.cpp, "#1275"]
paths: [tests/scenarios/visual_art_anvil.cpp, tests/scenarios/visual_machine_states.cpp, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
37 scenarios named `visual/art-<x>`, one file each (`tests/scenarios/visual_art_<x>.cpp`), all tagged
`"visual", "art"` and `needsRender = true` (extra tags: `belts` on art-belt-ports, `space` on art-station-doors,
`magic` on art-foci, `local` on art-rocket-flight). They need a real GL context and the LFS bytes, so they run **on
this PC, in the machine slot**. No batch in `.github/workflows/selfhosted.yml` selects any of those tags, so nothing
runs them automatically: run the scenario of the group you touched yourself. (With C: nearly full, add
`--scenario-no-record`; with the share offline, the shot checks fail on the baseline write.)
`visual/art-ranged` failed twice on the runner while it carried `combat` (#2663).

**The common shape** (read `visual_art_anvil.cpp` as the template): sandbox world by day; place the parts; wait
until `art::ArtModelFor(id)` is non-null and something drew; check a counter or the plot mesh; `c.shot(name, 100.0)`.
The shot is a recording for the eye: at tolerance 100 it never fails (`art.gotcha-shot-tolerance`). What can fail is
the counters, waits and deadlines.

**By subject (names verified; checks read only for art-anvil and art-part-tiles):**
- pipeline (Lighting's side): `art-model`, `art-skin`, `art-pixel`, `art-viewmodel`.
- parts: `art-anvil` (also the workpiece: `Machines_WorkpiecesDrawn() == 1`, plot mesh triangles drop),
  `art-bloomery` (adapters), `art-assemblers`, `art-lv-tools`, `art-transmission`, `art-research-table`,
  `art-essence-tank`, `art-casings`, `art-early-parts`, `art-steam-parts`, `art-electric-parts`,
  `art-rotation-parts`, `art-small-parts`, `art-meteorite`, `art-ruin-cache`, `art-part-tiles` (shape tiles: checks
  only that the materials exist and the blocks place).
- ports: `art-belt-ports`, `art-shaft-ports`.
- space: `art-rocket`, `art-rocket-flight`, `art-station`, `art-station-doors`.
- creatures and avatar: `art-woolback`, `art-quadrupeds`, `art-clucker-lurker`, `art-static-creatures`,
  `art-shade`, `art-avatar-held`, `art-avatar-poses`.
- held items: `art-pickaxe`, `art-held-tools`, `art-ranged`, `art-foci`.

Not covered by any scenario: chimney smoke points (`art.gotcha-smoke-not-turned`).

**On the runner:** `visual/machine-states` (tags `visual`, `factory`, `machines`; runs through `tag:factory`; #2773)
uses `art::ArtModels_TestEntry` with `test/machine_states.glb` and `Machines_TestLook`; it checks each look by the
luminance of the screen middle. It needs `tools/ci/lfs_models.sh` to have fetched the model: 3 failures before
that landed (2026-12-01), 17 passes since, to 2026-12-04.

None of these is in a `tools/ci/*.txt` list.

A new model's check goes into the scenario of its group, or a new `visual/art-<x>`; keep the tags to `visual`, `art`.

`art/inventory` (tests/scenarios/art_inventory.cpp, tags `art`, `local`: run by hand) shoots every animal species and every `PartType` except beams, four views each. A new part type appears in its output with no scenario edit.

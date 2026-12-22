---
id: progression.test-map-progression-bench-tiers
title: "The progression benches' tier thresholds: full stops at 7, ev starts at 9"
kind: test-map
area: progression
topics: [bench, tiers, ladder]
sources: [src/space/progression_test.cpp, resources/data/tiers.txt, "#3665"]
paths: [src/space/progression_test.cpp, resources/data/tiers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ce0e85ca kb-batch-11
status: draft
---
`src/space/progression_test.cpp` (run with `--test-progression`; not gtests):
- The full bench ends when `QuestBook_Tier()` reaches `need = full ? 7 : 5`. It needs only tier >= 7, so regrouping the
  tasks of tiers 8-10 in `resources/data/tiers.txt` cannot break it.
- The ev bench does `steps.clear(); BuildEv(); QuestBook_SetTier(9)`: it skips tier 8's tasks (visit ring, visit moon:
  not bench-covered) and ends on tier > 10, or tier 10 with all tasks Done.
- `BuildEv` carries and completes every target tiers 9-10 name: anorthite, helium3, nickel_iron_ore, platinum, iridium,
  superconductors, ev_hull, fusion_reactor, mass_driver, cargo_capsule -> launched_capsule.

**Gather quantities are not slack.** The early `add()` steps front-load fibre, logs, stone, clay, ore and coal in
amounts sized to the recipes later steps craft. Shrinking one can leave a later `Craft()` short of an ingredient; a step
fails after 120 s without finishing. Move a quantity to the step that needs it rather than cutting it.

When rewriting tiers 8-10, keep those targets covered by the ev bench steps or it fails. See also
`progression.gotcha-ev-bench-shared-net` and #3665.

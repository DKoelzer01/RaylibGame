---
id: progression.test-map-progression-bench-tiers
title: "The progression benches' tier thresholds: full passes at 7, ev starts at 9"
kind: test-map
area: progression
topics: [bench, tiers, ladder]
sources: [src/space/progression_test.cpp, resources/data/tiers.txt, "#3665"]
paths: [src/space/progression_test.cpp, resources/data/tiers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab67 kbp3-g2
status: draft
---
`src/space/progression_test.cpp` (run with `--test-progression`; not gtests):
- After its last step the full bench passes if `QuestBook_Tier() >= need` (`need = full ? 7 : 5`; the base run also
  passes at tier 4 with the gate on and all tier 4 tasks done). Regrouping the tasks of tiers 8-10 in
  `resources/data/tiers.txt` does not change the tier 7 threshold.
- The ev bench does `steps.clear(); BuildEv(); QuestBook_SetTier(9)`: it skips tier 8's tasks (visit ring, visit moon
  and its `get` tasks) and passes, after its last step, at tier > 10, or tier 10 with all tasks Done.
- `BuildEv` covers the targets of tiers 9-10: nickel_iron_ore, platinum_ingot, iridium_ingot, superconductor, placing
  fusion_reactor and mass_driver, launched_capsule.

**Gather quantities are not slack.** The early `add()` steps front-load fibre, logs, stone, clay, ore and coal in
amounts sized to the recipes later steps craft. Shrinking one can leave a later `Craft()` short of an ingredient; a step
fails after 120 s without finishing. Move a quantity to the step that needs it rather than cutting it.

When rewriting tiers 9-10, keep every target covered by the ev bench steps or it fails. See also
`progression.gotcha-ev-bench-shared-net` and #3665.

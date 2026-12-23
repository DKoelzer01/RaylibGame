---
id: progression.gotcha-recipe-gating-by-research-node
title: "Only a research node that names a recipe gates it: MV machine parts and most suit-module recipes are ungated, good_circuit is T6"
kind: gotcha
area: progression
topics: [research, recipes, tiers]
sources: [src/space/researchgate.cpp:ResearchGate_RecipeAllowed, resources/data/research.txt, resources/data/recipes.txt, "#3789", src/space/hostserver.cpp:NetBeltGateAllowed, src/space/belttool.cpp:BeltTool_Place]
paths: [resources/data/research.txt, resources/data/recipes.txt, resources/data/items.txt, src/space/researchgate.cpp, src/space/hostserver.cpp, src/space/belttool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kbp1-g4
status: draft
---
With the research gate on (default), `ResearchGate_RecipeAllowed` locks only recipes some node names with `unlocks recipe:<id>` (a machine's item with no recipe node takes the node that unlocks its `machine:<id>`);
a recipe no node names is "not gated here" (magic tome pages gate some items separately, `ResearchGate_TomeBlocksRecipe`). `tiers.txt` is the objectives table, not a per-item gate. So a recipe's effective
tier is its node's tier, or, with no node, whatever its materials force.

- **`good_circuit`** ("MV circuit", `items.txt`) is named by the tier 6 core node `advanced_circuits` (`research.txt`), so it
  cannot be crafted before T6 despite the name.
- **MV machine parts** (`mv_hull`, `mv_generator`, `mv_motor`, `mv_pump`, `recipes.txt`) are named by no node: craftable
  as soon as the materials exist. "MV" does not mean "T5-gated".
- **Suit-module hand recipes** (the "Environmental suit" block of `recipes.txt`: `field_suit`, `cooling_vest`,
  `oxygen_tank_module`, `battery_pack`, `insulation_module`, `lamp_upgrade`) are named by no node
  either. `thermal_regulator` (mv_hull 1, aluminium_plate 2, cloth 2) is named by the tier 5 `mv_power` node (`unlocks ... recipe:thermal_regulator`), so it is T5. `diving_gear` (T6) unlocks `diving_suit` only.
- `aluminium_plate` is effectively T5 (its ingot recipe sits behind the `aluminium` node).

**Parts gate the same way, through the machine index.** `ResearchGate_NodeForPart` (src/space/researchgate.cpp) looks up `PartCostItem(t)` then `PartMachineName(t)` (src/engine/plots.cpp). `PartMachineName` has no `Conveyor` case (default nullptr) and `PartCostItem(Conveyor)` is `"conveyor"` - so a conveyor is gated only if some node names the machine-index entry `conveyor`. Both logistics gates go through it: `NetBeltGateAllowed` (src/space/hostserver.cpp) maps Tube to `ResearchGate_RecipeAllowed(team, item)` (recipe id `tube`) and everything else to `ResearchGate_PartAllowed(team, PartType::Conveyor)`; `BeltTool_Place` (src/space/belttool.cpp) applies the same Conveyor check in single player when charging. Audit consequence: "unnamed = ungated" holds for parts too - to check whether belts or tubes are gated, grep research.txt's `unlocks` tokens, not just call sites.

**What to do:** to open a recipe at a tier, a research node must name it; do not pick `good_circuit` as a "T5 material".

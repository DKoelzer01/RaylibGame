---
id: progression.filemap-meteoric-metal-sources
title: "Where meteoric metal comes from: meteorites and the nickel_iron_ore split"
kind: filemap
area: progression
topics: [meteorite, nickel, magic-metal]
sources: [resources/data/models.txt, resources/data/tiers.txt, resources/data/items.txt, resources/data/machine_recipes.txt, "src/space/events.cpp:Landing", docs/project/design/underground.md, "#1473", "#2465"]
paths: [resources/data/materials.txt, resources/data/items.txt, resources/data/machine_recipes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 kb-factcheck-3893
status: draft
---

Meteorites are world-placed parts: resources/data/models.txt has `model part:meteorite meteorites/meteorite.glb` (a world-placed part whose id is its name, not its ore). A falling meteorite is staged in src/space/events.cpp: Impact carves the crater bowl (FoldTerrainEditsAsync under EditCause::Crater) and queues a Landing; when that fold is done AdvanceLandings publishes it and PlaceMeteorite places the PartType::Meteorite part. Ring rocks yield nickel_iron_ore (resources/data/tiers.txt task line `get nickel_iron_ore 8`; the item is in items.txt with the description "the arc furnace splits it into nickel and iron"), and the split recipe is `arc_furnace | nickel_ingot 1, iron_ingot 1 | nickel_iron_ore 2` in resources/data/machine_recipes.txt. The underground design (docs/project/design/underground.md) names the two magic metals "meteoric iron; a mana-touched metal at mana nodes"; resources/data/materials.txt has both, as `meteoric_iron` and `mana_steel`. `meteoric_iron_ore` comes from breaking a meteorite outside creative mode (src/space/events.cpp:Events_MeteoriteLoot, a 15% chance of 1-2) and from the `crater_gifts` table in resources/data/loot.txt. `mana_steel` is placed in the ground under mana nodes by src/space/manasteel.cpp, with magic on.

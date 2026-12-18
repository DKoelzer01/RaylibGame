---
id: progression.gotcha-component-ladder-stops-at-hv
title: The component/assembly ladder stops at HV; EV+ machines predate it
kind: gotcha
area: progression
topics: [components, tiers, machines, data]
sources: [resources/data/machine_tiers.txt, resources/data/items.txt, resources/data/recipes.txt, "#1614"]
paths: [resources/data/machine_tiers.txt, resources/data/items.txt, resources/data/recipes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-14 c820c9f1 kb-progression-tiers-3893m
status: draft
---
**Trap.** Extending the #1614 ladder (component shapes -> assemblies -> machines) upward, or writing a cost report over "every machine", while assuming an EV assembly tier exists.

**Cause.** The ladder was merged for the steam age and the LV/MV/HV tiers only. `machine_tiers.txt`'s `lv_assembler` variant line covers `LV MV HV` (`MV:mv_assembler HV:hv_assembler`) with no EV variant; `items.txt`'s assembly parts (`lv_motor`, `lv_pump`, `mv_motor`, `mv_pump`, `hv_motor`, the hulls) stop at HV - there is no `ev_motor` or `iv_motor`; `machine_recipes.txt` has no `ev_` rows. The endgame machines keep their flat pre-assembly hand recipes: `recipes.txt` builds `iv_hull` from titanium-alloy plate, superconductors and iridium, and `fusion_reactor` and `mass_driver` straight from `iv_hull` plus superconductors (and circuits, platinum/steel plates) - no EV/IV assembly layer.

**Do.** Treat EV+ machines as one flat hand recipe above their inputs; do not assume an assembly tier exists above HV.

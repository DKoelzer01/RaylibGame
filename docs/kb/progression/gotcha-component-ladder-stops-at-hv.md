---
id: progression.gotcha-component-ladder-stops-at-hv
title: The component/assembly ladder stops at HV; the IV endgame machines are flat hand recipes
kind: gotcha
area: progression
topics: [components, tiers, machines, data]
sources: [resources/data/machine_tiers.txt, resources/data/items.txt, resources/data/recipes.txt, "#1614"]
paths: [resources/data/machine_tiers.txt, resources/data/items.txt, resources/data/recipes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kb-progression1-factcheck
status: draft
---
**Trap.** Extending the #1614 ladder (component shapes -> assemblies -> machines) upward, or writing a cost report over "every machine", while assuming an EV or IV assembly tier exists.

**Cause.** The component parts and tier variants stop at HV. `machine_tiers.txt`'s `lv_assembler` variant line covers `LV MV HV` (`MV:mv_assembler HV:hv_assembler`) with no EV variant; `items.txt`'s assembly parts (`lv_motor`, `lv_pump`, `mv_motor`, `mv_pump`, `hv_motor`, `hv_pump`, the hulls) stop at HV - there is no `ev_motor` or `iv_motor`; `machine_recipes.txt` has no `ev_` rows. The endgame machines, `fusion_reactor` and `mass_driver` (both IV, 8192 V), have flat hand recipes: `recipes.txt` builds `iv_hull` from titanium-alloy plate, superconductors and iridium, and `fusion_reactor` and `mass_driver` straight from `iv_hull` plus superconductors (plus circuits, and platinum ingots or steel plates) - no EV/IV assembly layer.

**Do.** Treat the IV machines as one flat hand recipe above their inputs; do not assume an assembly tier exists above HV.

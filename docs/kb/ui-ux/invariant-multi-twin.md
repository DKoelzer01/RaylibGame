---
id: ui-ux.invariant-multi-twin
title: A twin (multi) inside a trigger payload is legal and creates no plan nodes
kind: invariant
area: ui-ux
topics: [spells, spell-grammar]
sources: ["src/space/spellcompile.cpp:Expand", "src/space/spellcompile.cpp:TriggerCarrier", "#3694", "#429"]
paths: [src/space/spellcompile.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2514bd7c kb-ui-cards-redo
status: draft
---
Expand's Multi case (src/space/spellcompile.cpp:197-212) is context-free: it wires each out pin to the payload node behind it (an EmptyMulti when there is none) wherever the multi appears, including inside a PlanTrigger's payload. A multi creates no PlanNode of its own, so it never shows in a plan or in Describe output. The TriggerCarrier rule (src/space/spellcompile.cpp:282-285) checks only the trigger token's own carriers list against the owning carrier (pn.carrier) - the effects behind a multi inside the trigger are not re-checked against the trigger's carriers. Example that compiles on a staff: g1/rt,bo,bu,oh,tw,to,bu,se,he/... (bolt -> Burn, on hit -> twin -> Touch Burn and Self Heal).

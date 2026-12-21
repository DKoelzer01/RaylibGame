---
id: water.decision-water-model
title: Water model rulings: infinite and finite water, 0.25 m cells, one fluid model
kind: decision
area: water
topics: [rivers, lakes, ponds, sea, cell-size, kinds]
sources: ["docs/notes/decisions.md Water (Plan 4, user answers)", "docs/notes/decisions.md Generic fluids (user, 2026-11-12)", "#714"]
paths: []
confidence: doc-derived
supersedes: [water.decision-infinite-finite, water.decision-cell-size, water.decision-generic-fluids]
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Sea, rivers and large lakes (over ~1 km^2) are infinite, rivers can be diverted, small lakes and ponds are finite once disturbed, cave water must work: docs/notes/decisions.md "Water (Plan 4, user answers)", 2026-11-11 on. On staging every lake is infinite (`water.deadend-drainable-lakes`).
Fluid cells are 0.25 m, 1 m is opt-in, saves record the cell size: same section, user 2026-11-17 (#714). Card: `water.switch-fluid-cell`.
One fluid model, kinds from resources/data/fluids.txt, kinds never mix, saves store fill + 256 x kind: "Generic fluids (user, 2026-11-12)". Cards: `water.fluid-kinds`, `water.kinds-never-mix`.

Superseded 2026-12-08 (user): all lakes are infinite now; only ponds drain (decisions.md "Answers to the open questions",
item 15; the Plan 4 line carries a "Superseded" note). Sea and rivers stay infinite; rivers can still be diverted.

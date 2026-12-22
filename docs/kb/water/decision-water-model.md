---
id: water.decision-water-model
title: "Water model rulings: infinite and finite water, 0.25 m cells, one fluid model"
kind: decision
area: water
topics: [rivers, lakes, ponds, sea, cell-size, kinds]
sources: ["docs/notes/decisions.md Water (Plan 4, user answers)", "docs/notes/decisions.md Answers to the open questions", "docs/notes/decisions.md Generic fluids (user, 2026-11-12)", "docs/notes/decisions.md Water option 3", "#714", "#4210"]
paths: []
confidence: doc-derived
supersedes: [water.decision-infinite-finite, water.decision-cell-size, water.decision-generic-fluids]
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: reviewed
---
Sea and rivers are infinite (rivers divertible), all lakes infinite, only ponds drain (decisions.md "Water (Plan 4, user answers)"; "Answers to the open questions" item 15, 2026-12-08); cave water must work.
0.25 m cells, 1 m opt-in (2026-11-17, #714); one fluid model, kinds never mix, saves store fill + 256 x kind ("Generic fluids", 2026-11-12).
The S0 hybrid is the authoritative water; IPBF particles are a client-side detail layer (decisions.md "Water option 3", 2026-12-17, and later IPBF rulings).

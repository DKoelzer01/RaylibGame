---
id: water.decision-water-model
title: "Water model rulings: infinite and finite water, 0.25 m cells, one fluid model"
kind: decision
area: water
topics: [rivers, lakes, ponds, sea, cell-size, kinds]
sources: ["docs/notes/decisions.md Water (Plan 4, user answers)", "docs/notes/decisions.md Answers to the open questions", "docs/notes/decisions.md Generic fluids (user, 2026-11-12)", "docs/notes/decisions.md Water option 3", "#714", "#4210", "decisions.md 2026-12-22", "decisions.md 2026-12-24"]
paths: []
confidence: doc-derived
supersedes: [water.decision-infinite-finite, water.decision-cell-size, water.decision-generic-fluids]
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: reviewed
---
**Going forward (user, 2026-12-25):** the S0 hybrid (2D shallow water + 3D voxel cells) replaces the brick water, which stays the default until then (`s0world::kNewWorldS0` is off). Build no new feature on the old water.
Rulings: docs/notes/decisions.md "S0 water becomes the default early" and "S0 is tested without the old water".

Sea and rivers are infinite (rivers divertible), all lakes infinite, only ponds drain (decisions.md "Water (Plan 4, user answers)"; "Answers to the open questions" item 15, 2026-12-08); cave water must work.
0.25 m cells, 1 m opt-in in the old water (2026-11-17, #714), S0 keeps 1 m cells (2026-12-21); one fluid model, kinds never mix, saves store fill + 256 x kind ("Generic fluids", 2026-11-12).
The S0 hybrid is the authoritative water; IPBF particles are a client-side detail layer (decisions.md "Water option 3", 2026-12-17, and later IPBF rulings).

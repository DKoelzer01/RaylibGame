---
id: water.invariant-pressure-needs-confined-full-donor
title: The pressure pass never pushes open water: upMove needs a full donor and a confined head
kind: invariant
area: water
topics: [fluids, pressure]
sources: [src/engine/fluidkernel.cpp:upMove, src/engine/fluidkernel.cpp:kConfined, "#2037", "#2762"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e4322e9f kb-review
status: draft
---
`upMove` returns 0 unless the giver cell is full, the cell above exists, is not solid and holds no different or full kind, AND the giver's head carries `kConfined` ("open water's head is no pressure", #2037). A head is confined only via capped cells (a cell with SOLID directly above); sideways head passes run only into or out of a capped cell, and the fall hold-back needs `kConfined` too.

Consequence: in an open channel or part-filled thin sheet (no full cell, no capped cell) the pressure pass is inert, so a unit test asserting "nothing moves" there isolates the column-pair path and the vertical fall; `p.pressure` (default true) cannot move it. Refines water.decision-fluid-rulings (pressure option A); the U-bend case is the capped one. Exact line positions were not checked; use code_body upMove.

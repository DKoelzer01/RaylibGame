---
id: water.invariant-pressure-needs-confined-full-donor
title: The pressure pass never pushes open water: upMove needs a full donor and a confined head
kind: invariant
area: water
topics: [fluids, pressure]
sources: [src/engine/fluidkernel.cpp:upMove, src/engine/fluidkernel.cpp:kConfined, src/engine/fluidkernel.cpp:headNow, src/engine/fluidkernel.cpp:headPrev, src/engine/fluidkernel.cpp:confinedPrev, "#2037", "#2762"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e4322e9f kb-review
status: draft
---
`upMove` returns 0 unless the giver cell is full, the cell above exists, is not solid and holds no different or full kind, AND the giver's head carries `kConfined` ("open water's head is no pressure", #2037). A head is confined only via capped cells (a cell with SOLID directly above); sideways head passes run only into or out of a capped cell, and the fall hold-back needs `kConfined` too.

`headNow` computes each cell's head for the next substep; `headPrev` feeds it: the slot's stored head, or for a non-full cell its surface `SH + F`, or 255 when full. In the full cell's neighbour loop `take(v, marked)` raises the open maximum `h` or the confined maximum `hc` (marked via `confinedPrev`), and the two vertical branches are asymmetric: the cell above contributes `headPrev + 255` (one row of fill units) with NO fullness test on the cell above - `headPrev` returns `SH + F` for a non-full cell, so a part-filled cell above still contributes `SH+F+255`. Only the cell BELOW is gated by `F >= CAP` before it contributes `headPrev - 256`. Sideways steps (`hn - 1`, always marked confined) run only into or out of a capped cell. The result carries `kConfined` only when `hc > h`.

Consequence: in an open channel or part-filled thin sheet (no full cell, no capped cell) the pressure pass is inert, so a unit test asserting "nothing moves" there isolates the column-pair path and the vertical fall; `p.pressure` (default true) cannot move it. Refines water.decision-fluid-rulings (pressure option A); the U-bend case is the capped one. Exact line positions were not checked; use code_body upMove.

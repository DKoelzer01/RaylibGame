---
id: water.invariant-pressure-needs-confined-full-donor
title: "The pressure pass never pushes open water: upMove needs a full donor and a confined head"
kind: invariant
area: water
topics: [fluids, pressure]
sources: [src/engine/fluidkernel.cpp:upMove, src/engine/fluidkernel.cpp:kConfined, src/engine/fluidkernel.cpp:headNow, src/engine/fluidkernel.cpp:headPrev, src/engine/fluidkernel.cpp:confinedPrev, "#2037"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
`upMove` pushes nothing unless the giver is full, the cell above can take its water (not solid, not full, no other kind)
and the giver's head carries `kConfined` ("open water's head is no pressure", #2037). Confinement starts only at capped
cells (solid directly above): sideways head passes run only into or out of one. The fall hold-back needs `kConfined` too.
So with no capped cell the pass itself pushes no water.

`headNow` still computes unmarked heads in open water and raises face wake requests, so a shortcut that skips it loses
those wakes. In it, the cell above contributes `headPrev + 255` without a fullness test; only the cell below must be full
(`headPrev - 256`).

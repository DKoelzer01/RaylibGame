---
id: water.subsystem-swe3d-cell-support
title: "swe3d cells: support, head, roof and rising-slab rules that keep the 3D solver from blowing up"
kind: subsystem
area: water
topics: [swe, swe3d, shallow-water]
sources: [src/engine/swe3d.cpp:Cells::passHeads, src/engine/swe3d.cpp:Cells::passFaces, src/engine/swe3d.cpp:Cells::passImpulse, src/engine/swe3d.cpp:Cells::passLimit, "#4176", "PR #4192"]
paths: [src/engine/swe3d.cpp, src/engine/swe3d.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
`swe::Cells` keeps momentum per cell. Each rule answers an instability; keep them when editing the passes.

- Support has a suction band: under water, a partly filled cell still holds the column above while `f >= cap - ten`.
  A rounding loss of 1 um must not drop a column into free fall.
- Overfill (`K * (f - cap)`, the slot) stays local to its cell; only the static head propagates down a column.
- A rising surface slab with nothing pressing it slows at g and stops at zero velocity, never past it.
- Supported water in a partly filled cell does not leave through the roof unless the cell above holds supported water
  (`passFaces`). Otherwise the sprayed water falls back and drives a circulation (U-bend out of level).
- Falling (unsupported) water above presses on nothing: that face gives 0 force (`passImpulse`).
- Donors thinner than 1 mm round transfers away from zero; a limited cell gives its rounding remainder to its largest
  face. Without these, droplets hang.
- Gate: `Swe3Pressure.UTubeLevelsEqual` (enabled).

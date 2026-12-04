---
id: water.deadend-drainable-lakes
title: Ruled out: small lakes as finite, drainable water
kind: deadend
area: water
topics: [lakes, ponds]
sources: [src/engine/voxel.cpp:PlanetField::drainableLake, "#360", "docs/notes/decisions.md Water (Plan 4)"]
paths: [src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Idea: lakes of at most 2 bake cells (~8 ha) are finite, so the simulation can drain them like ponds (user, 2026-11-13:
large lakes cannot be drained).

Tried and switched off: in `PlanetField::drainableLake`, `kDrainableCells = 0` with the comment "a 2-cell lake held
~486,000 m^3 and did not settle (#360); ponds come from the bake instead". So `waterSourceAt` returns kind 2 (infinite
lake) for every lake, and only ponds (kind 3) are finite.

Do not turn it back on to "make lakes drainable": the volume is far beyond what a site can hold awake. Finite standing
water comes from ponds (`pondOfCell`; with terrain option B from the 50 m routing, #2039 in decisions.md).
(The 486,000 m^3 figure is the code comment's; not re-measured.)

Against the ruling? decisions.md (Plan 4) says small lakes and ponds are finite once disturbed. The owner's reading
(2026-12-04): the code is deliberate; ponds carry the ruling's intent (small standing water that drains), small lakes
wait for a simulation that can hold their volume. The user has not confirmed that reading: a spec that needs a
drainable lake asks first.

---
id: water.gotcha-swe3d-deep-water-vertical-drift
title: "Deep-water vertical drift in swe3d was a passFaces bug, fixed by PR #4535; three things remain"
kind: gotcha
area: water
topics: [swe, swe3d, seam, gates]
sources: [src/engine/swe3d.h, src/engine/swe3d.cpp, src/engine/swe_scenes.cpp, src/engine/swe_tier.cpp]
paths: [src/engine/swe3d.h, src/engine/swe3d.cpp, src/engine/swe_scenes.cpp, src/engine/swe_tier.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-15 a68711f1
status: draft
---

# Deep-water vertical drift in swe3d was a passFaces bug, fixed by PR #4535; three things remain

The vertical instability of deep open 3D columns was a bug in `passFaces` in src/engine/swe3d.cpp: the supported
downward transfer was scaled by the donor's fill fraction, so thin surface slabs (about 0.2 m) pumped themselves.
It is fixed by PR #4535. The gate `Swe3Deep.LakeHoldsLevel` (added by PR #4535, in the swe tests) asserts that an
all-3D lake holds its level.

Still open:
- (a) The lateral port in `passFaces` pumps water across an open 2D/3D seam: a held box in a deep lake gains water
  even with `seamMomentum` off. This is why scene G's seam step (`SweScenes.G_TwoStoreyFlood`) is still a study,
  not a gate.
- (b) Deep lakes (about 6 m and deeper) are unstable at the normal substep. A depth-linked time-step limit is not
  covered by the slot CFL.
- (c) A water level exactly on a layer boundary grows slowly.

Do not loosen the G gate to get past this: water.gotcha-swe-gates-live-in-code (gates are fixed in the kernel).

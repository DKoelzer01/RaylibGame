---
id: water.gotcha-swe3d-deep-water-vertical-drift
title: "Deep-water vertical drift in swe3d was a passFaces bug, fixed by PR #4535; the follow-up gates"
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

# Deep-water vertical drift in swe3d was a passFaces bug, fixed by PR #4535; the follow-up gates

The vertical instability of deep open 3D columns was a bug in `passFaces` in src/engine/swe3d.cpp: the supported
downward transfer was scaled by the donor's fill fraction, so thin surface slabs (about 0.2 m) pumped themselves.
It is fixed by PR #4535. The gate `Swe3Deep.LakeHoldsLevel` (added by PR #4535, in the swe tests) asserts that an
all-3D lake holds its level.

Once open after that fix, now gated:
- A lake held as a 3D box across a 2D/3D seam: `SweHybrid.SeamLakeHoldsLevel` (swe_tier.cpp).
- A 10 m all-3D lake at the default substep: `Swe3Deep.TenMetreLakeHoldsLevel` (swe3d.cpp).
- Scene G's time-averaged seam step: `SweScenes.G_TwoStoreyFlood` and `SweScenesAuto.G_TwoStoreyFloodStudy`
  (swe_scenes.cpp).

Not re-checked since 2026-12-15: a disturbed water level exactly on a layer boundary grew slowly.

Do not loosen these gates: water.gotcha-swe-gates-live-in-code.

---
id: water.gotcha-swe3d-deep-water-vertical-drift
title: "Deep water in swe3d: what was fixed and which gates hold it"
kind: gotcha
area: water
topics: [swe, swe3d, seam, gates]
sources: [src/engine/swe3d.cpp:passFaces, src/engine/swe3d.h:cflPressurePermille, src/engine/swe_tier.cpp, src/engine/swe_scenes.cpp, "#4535", "#4993", "#4176"]
paths: [src/engine/swe3d.h, src/engine/swe3d.cpp, src/engine/swe_tier.cpp, src/engine/swe_scenes.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: draft
---
Symptom that was: a deep all-3D lake pumped itself up. Cause (fixed, PR #4535): in `passFaces` (src/engine/swe3d.cpp)
supported water moving down through its cell's floor was scaled by the donor's fill fraction, so thin surface slabs
(about 0.2 m) sank slower than the lake rose. Gate: `Swe3Deep.LakeHoldsLevel`.

Also held by gates:
- Deep lakes: `Swe3Deep.TenMetreLakeHoldsLevel`; the pressure wave's own CFL number
  `Config3::cflPressurePermille` (#4993, `Swe3Deep.LakeAtCflLimitSettles`).
- Seam pump into a held 3D box: a drowned side port takes inflow at the cell's velocity
  (`SweHybrid.SeamLakeHoldsLevel`).
- A level at a cell top across the seam: `SweHybrid.SeamPortToggle`.
- Scene G's time-averaged seam step: `SweScenes.G_TwoStoreyFlood` and `SweScenesAuto.G_TwoStoreyFloodStudy`
  (swe_scenes.cpp).

Do not loosen gates: `water.gotcha-swe-gates-live-in-code`.

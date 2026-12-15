---
id: water.gotcha-swe3d-deep-water-vertical-drift
title: "3D cells of deep open water build vertical velocity and drift, so the scene G seam-step gate cannot be met until swe3d's vertical stability is fixed"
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

# 3D cells of deep open water build vertical velocity and drift, so the scene G seam-step gate cannot be met until swe3d's vertical stability is fixed

In the S0 hybrid, 3D voxel columns of deep open water (several metres) build up vertical velocity (m/s) and pump
water across an open lateral 2D/3D seam, so scene G's time-averaged seam step (MeanStepUm in src/engine/swe_scenes.cpp,
gated in SweScenes.G_TwoStoreyFlood and SweScenesAuto.G_TwoStoreyFloodStudy) cannot reach its gate until swe3d's
vertical stability is fixed. The failure is the 3D solver's vertical mode: the mass and seam ledger checks stay at
zero while the step gate fails.

Suspects (unconfirmed):
- Slot K overfill / suction mode in src/engine/swe3d.cpp: Config3 slotK (head per um of overfill) and
  tensionPermille (suction limit) in src/engine/swe3d.h; Cells::passHeads propagates the static head down a column
  but not the overfill, so a deep column can oscillate vertically.
- Surface-slab motion in src/engine/swe3d.cpp (Cells::step, passFaces, passImpulse): a several-metre column can
  build |vz| that the 2D side sees across the seam.

Do not "fix" this by loosening the G gate: water.gotcha-swe-gates-live-in-code (gates are fixed in the kernel).
Locations: water.test-map-swe-scenes, water.filemap-swe-seam.

Repro idea: a flat lake entirely in 3D cells (Cells only, no Coupled), several metres deep, run 120 s, watch max
|vz|; if it grows to metres per second the drift is in swe3d itself, not the seam coupling.

In the auto G study the 3D box follows the tier mask of src/engine/swe_tier.cpp, so the deep floodplain columns sit
inside the box and drift pumps across its seam.

No new tests: SweScenes.G_TwoStoreyFlood (already in base) is the sanity test.

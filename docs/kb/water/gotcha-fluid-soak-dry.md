---
id: water.gotcha-fluid-soak-dry
title: Ground soak: the SOAK switch, the shared dry pass, and what silently disables it
kind: gotcha
area: water
topics: [fluids, soak, dry]
sources: [src/engine/fluid.cpp:DryStep, src/engine/fluid.cpp:Classify]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 59939ba6 kb-cards-water-terrain-3893b
status: draft
---
`RAYLIBGAME_SOAK` (EnvFlag, default off) enables ground soaking. The dry pass `DryStep(f, filmThin, soilSoak)` reports
a cell dry at or below the film floor, otherwise only when the film-thinning or soil-soak branch fired - with SOAK off
films still dry but the ground never soaks. The dry pass is host-side and shared by both paths; kernel evaporation is
soil-unaware, so soak parity is structural, not measured.

What silently disables soak:
- `RAYLIBGAME_FLUID_NOEVAP=1` turns off the whole dry pass, soak included.
- A built part near the fluid cell suppresses the soak bit (`nearPart` in `Classify` / `SoaksAt`): soak pens must be
  terrain-only.
- Pour size decides: one fill unit is about a millimetre; a film-level pour thins and soaks away (tick constants
  `kFilmThinEvery` / `kFilmDryTicks` in fluid.cpp - read them, never pin numbers), a big pool never reaches the dry
  floor.
- Soil has no save state: the bitmap is derived by `Classify`, rebuilt on load; soil is an unbounded sink - a soak
  experiment does not survive a save/load round trip.

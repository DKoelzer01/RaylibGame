---
id: terrain.pond-still-water
title: Ponds as one rule (RAYLIBGAME_STILL_WATER, #2526 step 5b)
kind: subsystem
area: terrain
topics: [ponds, water, bake]
sources: ["src/engine/voxel.cpp:PlanetField::stillPond", "src/engine/voxel.cpp:pondShore", "docs/notes/decisions.md (Ponds as one rule)", "#2526", "src/engine/voxel.cpp:PlanetField::waterElevation"]
paths: [src/engine/voxel.cpp, src/engine/voxel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
The ruling and its values are in decisions.md ("Ponds as one rule", GUESS values on #2479); this card is the code map.
`PlanetField::stillPond(index, reason)` fits a pond's shore once from the bake's ground (`PlanetErosion::heightAt`,
`FitPondShore`: 16 radii by diamond angle, no trig; level = min(bake level, lowest ring ground at the cap + 1 m)). Derived
per pond index behind `pondOfCell`'s per-thread cache, not stored in the bake: no `kErosionBakeVersion` bump.
`pondShore(p, dir)` is the one shore query used by `waterElevation`, `inlandWaterNear`, `waterSourceAt` and the pond mud
material. In `elevation()` (pond lambda, with a bake and `StillWater()`) detail is cleared inside the shore over 12 m, a bowl
goes under the level and a bank 0.3 m over it fades out: the pond bank is the second place water raises ground (after river
freeboard). `RAYLIBGAME_STILL_WATER=0` (first char '0') restores the old rule (rim re-fit, circles, #2039 bank); runtime
only, in no cache key. Bowl depth is no longer a reject with the switch on. `PondCensus` (dryInside, openBank, maxBank,
shoreSamples) is asserted by `world/ponds`. Constants `kStill*` in voxel.cpp are GUESS.

**`waterElevation` order** (moon and sandbox: none): (1) a lake's level where `lakeAt` gives `outside <
kLakeMargin`; (2) outside a lake, or in its margin (`outside > 0`), the nearest river within 60 m and
`halfWidth * 1.05`, which replaces a lake level only if lower (#2605); (3) `max` with any pond whose shore covers the
point, with no comparison to the river. So a perched pond or a lake can lift the surface above the river's own level
while the network's levels never rise (`world/rivers-downstream`, #2875). `debugColumn` prints no pond term.

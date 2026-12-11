---
id: terrain.gotcha-rock-feature-gates
title: PlanetField::rockFeature never returns rock on moons, coarse samples, off-band heights or low ground
kind: gotcha
area: terrain
topics: [rocks, tests, density]
sources: ["src/engine/voxel.cpp:PlanetField::rockFeature"]
paths: [src/engine/voxel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`PlanetField::rockFeature(p, d, surface, footprint)` returns -1e9 (never a rock) when: the field is a moon; the footprint is
coarse (the fade weight `2 - fp/4` reaches 0, i.e. fp >= 8 m); the height above the ground `d - surface` is over 14 m or
under -3 m; or the ground's elevation above sea level is under 4 m (sea, beaches, shallows). Tors sit in `rockMask`
patches; boulders are at most one per 24 m cell, 1.2-5 m across. A test that needs generated rock must pick a point that
passes every gate and assert `rockFeature > 0`, not just that density is solid (solid density can be ordinary ground).

---
id: water.deadend-film-dead-band
title: "Ruled out: a per-cell film dead band; the shipped dead band is run depth (minSpread)"
kind: deadend
area: water
topics: [fluids, kernel, films]
sources: ["#3681", "#3618", src/engine/fluidkernel.cpp:Pass::colPair, src/engine/fluidkernel.cpp:Pass::fall, src/engine/fluid.cpp:Fluid::LoadKinds, resources/data/fluids.txt]
paths: [src/engine/fluidkernel.cpp, src/engine/fluid.cpp, resources/data/fluids.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kbb2-g4
status: draft
---
Ruled out by user ruling (issue #3681 comment 2026-12-12; that comment also records the related #3618 ruling): the sim gets no per-cell fill dead band. The shipped dead band is run depth: lateral flow requires run depth (surface over the pair's higher bed) >= minSpread (water = 10 units; 0.25 m cells, 1 fill unit ~ 0.98 mm, so ~ 1 cm). Gates: Pass::colPair (`h < minSp` -> `q = 0`, films rest), plus the face and wake rules in src/engine/fluidkernel.cpp; minSpread comes from resources/data/fluids.txt via Fluid::LoadKinds (default 10). Vertical fall is not gated by minSpread (Pass::fall). Film evaporation is not a dead band: it removes water. A per-cell band N=2-4 would only touch thin cells inside runs already >= 10 deep - far narrower than DF's 1/7 rule (~36 units). Do not propose a dead band without reopening the ruling: it changes sim results, so pinned sim hashes (e.g. TEST(FluidKernel, BeginTickDeltaFillIsBitIdentical)) may need re-baselining.

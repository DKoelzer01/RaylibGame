---
id: core.gotcha-dirt-not-build-material
title: "dirt" is not a build material: use "stone_brick" in hotbar and building tests
kind: gotcha
area: core
topics: [tests, building, hotbar]
sources: ["src/engine/plots.cpp:kBuildMaterials", "src/engine/plots.cpp:BuildMaterialForItem", "#1098", "kb proposal 2090"]
paths: [src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 222c0466 kb-batch-6
status: draft
---
`kBuildMaterials` (src/engine/plots.cpp) has no `dirt`: loose ground is terrain only (#1098), and `BuildMaterialForItem("dirt")` returns -1. `stone_brick` is the first material (index 0).

A test or spec that needs the hotbar to take the build-material path puts `stone_brick` (or another item of that table) in the slot. With `dirt` the selection takes another branch without saying so.

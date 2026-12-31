---
id: terrain.invariant-scatter-bands
title: Dense scatter cells scale trees and bushes so stones keep their share
kind: invariant
area: terrain
topics: [trees, plants, stones, scatter]
sources: [src/engine/trees.cpp:ScatterBands, src/engine/trees.cpp:BuildTile, "#1936"]
paths: [src/engine/trees.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-review-3893
status: draft
---
`BuildTile` gives each scatter cell one roll over three bands: a tree, then a bush, then a loose stone. `pStone` is
`0.025 * flora.stones`. Where `pTree + pBush > 1 - pStone` (dense biomes), `ScatterBands` scales `pTree` and `pBush` down
proportionally, so the stone band keeps its share; sparse cells pass through unchanged.

If broken: dense jungle has no room for stones, the first stone tools' material. Unit test
`Trees.ScatterKeepsStoneShare`.

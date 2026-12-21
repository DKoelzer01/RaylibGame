---
id: lighting.invariant-data-load-defaults
title: Item-data loaders ship code defaults; the data file overrides them
kind: invariant
area: lighting
topics: [data-files, defaults, item-data]
sources: ["src/engine/trees.cpp:WoodSpeciesInfo", "src/engine/inventory.cpp:Item_GlowOf", "#439"]
paths: [src/engine/trees.cpp, src/engine/inventory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 kbcards-lighting-3c
status: draft
---
Every item-data loader ships its defaults in code and lets the data file override them. WoodSpeciesInfo (src/engine/trees.cpp) builds a static table from WoodSpeciesDefaults, then overwrites rows when resources/data/trees.txt opens; Item_GlowOf (src/engine/inventory.cpp) does the same behind a static loaded flag. Paths are repo-root relative, so tests must run from the repo root. Empty lines and '#' comment lines are skipped. There is no shared parser and each file's format differs (trees.txt: space-separated keys; item_glow: pipe-separated, numbers via atoi/atof, bad tokens skipped) - see core.data-files.

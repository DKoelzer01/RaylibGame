---
id: space.gotcha-build-material-list
title: Build materials come from kBuildMaterials in plots.cpp, not items.txt
kind: gotcha
area: space
topics: [plots, items, data]
sources: ["src/engine/plots.cpp:kBuildMaterials", "src/engine/plots.cpp:BuildMaterialForItem", "resources/data/items.txt", "#3244", "#1098"]
paths: [src/engine/plots.cpp, src/engine/plots.h, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-factcheck
status: draft
---
`BuildMaterialForItem(const char* item)` (src/engine/plots.h, plots.cpp) is a linear `strcmp` over the `kBuildMaterials[]`
table and returns its index or -1. It never reads resources/data/items.txt, so the buildable items are a subset of the
item file: a data file whose palette must satisfy `BuildMaterialForItem(item) >= 0` has to name table members. Read the table
before relying on one: besides bricks, planks, logs, glass, plaster, metals and gem blocks it includes slate, thatch, vines,
brass, composite_panel and glow_crystal (#3244 E5). Stone, marble, granite, basalt, sandstone and limestone are items but
not build materials: their _brick forms are (and cracked_marble, mossy_stone_brick).

There is no straw, reed mat or papyrus item or material. Callers pass `.c_str()`: it takes a C string.

Duplicates in the table are deliberate (#1098, comment above it): saves store a part's material INDEX, so the order is kept and a slot is relabelled rather than removed - stone_brick appears three times and brick twice. `BuildMaterialForItem` is a first-match-wins `strcmp`, so an item listed twice is always built from its first slot; the later slot only keeps old parts whose saved index points there. `BuildMaterial` (src/engine/plots.h) is `{item, name, color}` - no durability field.

---
id: space.gotcha-build-material-list
title: Build materials come from kBuildMaterials in plots.cpp, not items.txt; there is no thatch
kind: gotcha
area: space
topics: [plots, items, data]
sources: ["src/engine/plots.cpp:kBuildMaterials", "src/engine/plots.cpp:BuildMaterialForItem", "resources/data/items.txt", "#3244", "#1098"]
paths: [src/engine/plots.cpp, src/engine/plots.h, resources/data/items.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`BuildMaterialForItem(const char* item)` (src/engine/plots.h, plots.cpp) is a linear `strcmp` over the `kBuildMaterials[]`
table and returns its index or -1. It never reads resources/data/items.txt, so the buildable items are a subset of the
item file: a data file whose palette must satisfy `BuildMaterialForItem(item) >= 0` has to name table members (stone_brick,
iron_plate, glass, the plank, brick, plaster, glass-colour, log and gem-block entries; list the table before relying on one).
Stone, marble, granite, basalt, sandstone and limestone are items but not build materials: only their _brick forms are.
(Member list from the proposal, checked against the table on 2026-12-08, not re-read in full.)

items.txt has no thatch, straw, reed mat or papyrus either, so a roof palette that wants thatch must substitute an
existing item (pine_planks as wood shingle; white_plaster or red_plaster for a low-durability wear tier). A new data file
naming "thatch" fails the check. Callers pass `.c_str()`: it takes a C string.

Duplicates in the table are deliberate (#1098, comment above it): saves store a part's material INDEX, so the order is kept and a slot is relabelled rather than removed - stone_brick appears three times and brick twice. `BuildMaterialForItem` is a first-match-wins `strcmp`, so an item listed twice is always built from its first slot; the later slot only keeps old parts whose saved index points there. `BuildMaterial` (src/engine/plots.h) is `{item, name, color}` - no durability field.

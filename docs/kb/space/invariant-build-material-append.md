---
id: space.invariant-build-material-append
title: "kBuildMaterials is append-only: saves and the network store the index"
kind: invariant
area: space
topics: [plots, saves, protocol]
sources: ["src/engine/plots.cpp:kBuildMaterials", "src/engine/plots.h:Part", "#3244"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g1
status: draft
---
`kBuildMaterials[]` (src/engine/plots.cpp) is sized by `sizeof`, but the unit test `BuildMaterials.AppendedKeepOldIndices`
asserts the count: update it with a new entry. `Part::material` is a `uint8_t` (src/engine/plots.h) holding the table
index for shapes; saves write it as a number and `NetPart::material` is also a byte. So add materials at the END (the
index must fit a byte); inserting or reordering changes the material of saved parts (an item listed twice is built from
its first slot only, see the table's comment). A new building material needs the table entry plus an item in items.txt and recipes.txt; its look comes from the
item-to-pattern mapping in plots.cpp (check it for the new item). See `space.gotcha-build-material-list`.

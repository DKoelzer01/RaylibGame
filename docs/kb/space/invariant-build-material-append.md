---
id: space.invariant-build-material-append
title: kBuildMaterials is append-only: saves and the network store the index
kind: invariant
area: space
topics: [plots, saves, protocol]
sources: ["src/engine/plots.cpp:kBuildMaterials", "src/engine/plots.h:Part", "#3244"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`kBuildMaterials[]` (src/engine/plots.cpp) is sized by `sizeof`, with no fixed-size array or count assert, and
`Part::material` is a `uint8_t` (src/engine/plots.h) holding the table index; saves write it as a number and
`NetPart::material` is also a byte (unverified here). So adding materials at the END is safe up to 255 entries; inserting
or reordering shifts every saved building (an item listed twice is built from its first slot only, see the table's
comment). A new building material needs the table entry plus an item in items.txt and recipes.txt; its look comes from the
item-to-pattern mapping in plots.cpp (check it for the new item). See `space.gotcha-build-material-list`.

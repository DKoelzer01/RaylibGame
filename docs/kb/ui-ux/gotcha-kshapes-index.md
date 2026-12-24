---
id: ui-ux.gotcha-kshapes-index
title: "A kShapes index is not a PartType value"
kind: gotcha
area: ui-ux
topics: [building, ui]
sources: ["src/engine/plots.h:kShapes", "src/space/shapepicker.cpp:TileName", "#3406"]
paths: [src/engine/plots.h, src/space/shapepicker.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
`kShapes` (src/engine/plots.h) lists the build shapes as `PartType` values, but `PartType` is not dense in shapes: connectors, machines and rocket parts sit between the structure shapes and the detail shapes. So `(PartType)i` for a `kShapes` index i matches only for the first seven (the structure shapes) and names the wrong part after them.

**Do:** map an index through `kShapes[i]` (as `TileName` in src/space/shapepicker.cpp does), and in tests compare against the `PartType` enumerator, never the raw index.

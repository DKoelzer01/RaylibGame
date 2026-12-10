---
id: water.gotcha-dig-beside-river
title: A dig beside a river turned the hole into an infinite source
kind: gotcha
area: water
topics: [rivers, classification, digging]
sources: [src/engine/fluid.cpp:Classify, "#1520", "#559"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Symptom (#1520): a hole dug in a river bank flooded with no path to the river.

Cause: `Classify` gave generated water to every open cell under the river's level. The dig opened cells that straddled
the level, so they became `kSource` cells: an infinite source inside the hole.

Rule in place: a cell an edit changed holds generated water only if it held it **before** the edit: the level must
stand over the original ground in that cell (`wasWater`). Other dug space is `kDug` and fills only by flow from the
river's own cells. A/B: `RAYLIBGAME_GEN_ORIGINAL_GROUND=0` = before #1520.

Sibling rule (#559): open cells under a roof of ground get no generated water;
they are `kDug` too.

What to do: a change to `Classify` runs the dig scenarios (`water.test-map-water-scenarios`) and `fluid/flow`, which
fails when river cells stop filling to their level (the water never sleeps).

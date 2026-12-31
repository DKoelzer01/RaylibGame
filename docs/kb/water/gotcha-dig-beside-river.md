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
verified: 2026-12-22 1d40db8b kb-factcheck-3893
status: reviewed
---
Symptom (#1520): a hole dug in a river bank flooded with no path to the river.

Cause: `Classify` gave generated water to every open cell under the river's level. The dig opened cells that straddled
the level, so they became `kSource` cells: an infinite source inside the hole.

Rule in place: a cell an edit changed holds generated water only if it held it **before** the edit: the level must
stand over the original ground in that cell (`wasWater`). Other dug space gets none and fills only by flow from the
river's own cells. A/B: `RAYLIBGAME_GEN_ORIGINAL_GROUND=0` = before #1520.

Sibling rule (#559): open cells under a roof (ground or build parts) get no generated water. In a river, lake or sea
those in the water's band are flagged `kDug`, so water can reach them from the side; pond cells are not flagged by this
rule.

What to do: a change to `Classify` runs the dig scenarios (`water.test-map-water-scenarios`) and `fluid/flow`, which
fails when river cells stop filling to their level (the water never sleeps).

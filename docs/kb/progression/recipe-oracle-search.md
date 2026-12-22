---
id: progression.recipe-oracle-search
title: "Finding surface clay and ore in a test: the DigClay / FindOre pattern"
kind: recipe
area: progression
topics: [tests, oracle, terrain]
sources: ["src/space/progression_test.cpp (Offset, DigClay, FindOre)", "src/engine/inventory.h:OreKindOf"]
paths: [src/space/progression_test.cpp, src/engine/inventory.h]
confidence: session-claim
supersedes: []
verified: "2026-12-10 92d03199 kb-review (unverified: line ranges not re-read)"
status: draft
---
`Offset(east, north)` builds a tangent-offset direction from up = normalize(home) and radius = field->radius (t1 =
normalize(cross(up, {0,1,0})), t2 = cross(t1, up); degenerate at the poles). The four-argument form is PtAct_Offset in
src/space/ptaction.cpp. Surface point = `d * (radius + field->elevation(d))`; dig point = surface - d * depth.
DigClay sweeps rings r = 0..600 step 4 (64 samples a ring, 1 when r < 1) at depths 0.8 / 1.5 / 2.2 m, accepting
`baseDensity >= ISO_LEVEL && material == Clay`. FindOre sweeps a grid e,n = -160..160 step 4 at depths 10..90 step 4,
accepting `baseDensity >= ISO_LEVEL && material == Ore` and filing each point under `OreKindOf(*body, p)`. For each of
bauxite_ore, ilmenite_ore, coal, iron_ore, copper_ore and tin_ore still under 40 points it then sweeps e,n = -800..800
step 8 at depths 10..300 step 4, stopping at about 400. Surface-material searches (clay, dirt) use the shallow rings; ore uses the deep grid.

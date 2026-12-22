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
`Offset(up, radius, east, north)` builds a tangent-offset direction (t1 = normalize(cross(up, {0,1,0})), t2 = cross(t1, up);
degenerate at the poles). Surface point = `d * (radius + field->elevation(d))`; dig point = surface - d * depth.
DigClay sweeps rings r = 0..600 step 4 (64 samples a ring, 1 when r < 1) at depths 0.8 / 1.5 / 2.2 m, accepting
`baseDensity >= ISO_LEVEL && material == Clay`. FindOre sweeps a grid e,n = -160..160 step 4 at depths 10..90 step 4,
accepting `material == Ore` and comparing `OreKindOf(*body, p)` with the ore name (coal, iron_ore, copper_ore, tin_ore,
bauxite_ore, ilmenite_ore). Surface-material searches (clay, dirt) use the shallow rings; ore uses the deep grid.

---
id: water.gotcha-plantedfault-cold-sites
title: CrustLava and Waterworks_Update gate internally: cold sites for getenv branches
kind: gotcha
area: water
topics: [planted-faults, fluids, waterworks]
sources: [src/engine/plantedfault.h:PlantedFault, src/engine/fluid.cpp:CrustLava, src/space/waterworks.cpp:Waterworks_Update, "#3715"]
paths: [src/engine/fluid.cpp, src/space/waterworks.cpp]
confidence: code-verified
supersedes: [water.gotcha-crust-lava-wall-clock]
verified: 2026-12-12 da2dbf0b kb-cards
status: draft
---
`plantedfault.h` allows a `PlantedFault` getenv branch only at a cold call site, never in a hot loop (#3715).

`CrustLava` (src/engine/fluid.cpp:CrustLava) is called by every fluid update but returns until `gCrustTicks >= nextScan`, then sets `nextScan = gCrustTicks + kCrustEveryTicks` (20 ticks = 0.5 s nominal). `Waterworks_Update` (src/space/waterworks.cpp:Waterworks_Update) runs every frame, but each pump's `Fluid::Take(*body, intake, want, 2.5f)` runs only on the 0.5 s accumulation pass.

A fault branch after these gates satisfies the cold-site rule (#3715 slice 2); do not add one before them.

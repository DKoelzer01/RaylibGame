---
id: progression.gotcha-machineview-freshness
title: MachineView carries no food freshness: the UI cannot show it from the wire struct
kind: gotcha
area: progression
topics: [factory, ui, machines, food]
sources: [src/engine/factory.h:MachineView, src/engine/factory.cpp:Stack, "#3802", "#3906"]
paths: [src/engine/factory.h, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 p2-3893-batch2
status: draft
---
**Trap.** `MachineView` (src/engine/factory.h:48-73), the struct the UI reads, carries inSlots/inCenti/inData/outData plus the rotation fields (rpm, rotStatus, speedPercent, stressPercent) -- and no food-freshness field. Freshness lives engine-side: `Stack::freshLeft` (src/engine/factory.cpp:73), filled lazily on rot conversion (:2016-2017) and saved under the "fr" tag (:1298 and :3795, #3802).

**So** a UI that shows chest contents cannot display freshness from `MachineView` alone; the wire struct drops it. Showing freshness in the UI (#3906 wants it) means extending the view struct or adding a query, not changing the stack or the save.

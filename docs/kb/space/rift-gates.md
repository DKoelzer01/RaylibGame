---
id: space.rift-gates
title: "Rift gates: seed-derived pairs, saved repair state, data-file costs"
kind: subsystem
area: space
topics: [structures, rift, saves]
sources: ["src/space/structures.cpp:RiftPairFor", "src/space/structures.cpp:Structures_InteractRift", "src/space/structures.cpp:Structures_TravelRift", "resources/data/gate_relics.txt", "#3804", "#3859", "#3860"]
paths: [src/space/structures.cpp, src/space/structures.h, src/space/buildtool.cpp, resources/data/gate_relics.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
A rift is a pair of structure sites. `RiftPairFor(pf, start, body)` derives both ends from the terrain seed and spawn start
(up to `kRiftTries` = 96 draws per end; end 1 at least `kRiftApart` = 6000 m from end 0); `RiftEnd(..., k, ...)` reads one.
The pair itself is never saved. Saved repair state: `repairedEnds` (body name -> repaired ends 0/1; `structure_rifts` lines);
`RiftRepaired(body)` needs both.

So changing the pair search moves every gate's repair and travel points, also on old saves, while parts already built stay
where they were saved. New gate features reuse `repairedEnds` + `RiftEnd` and store no pair data.

Callers use `Structures_InteractRift` / `Structures_TravelRift` (wired in `MachineInteract`), which pick the end in range.
`Structures_RepairRift(k)` checks no player distance: a wrong k repairs the other end.

Costs: `resources/data/gate_relics.txt`, `piece <item> <count>` lines taken at each end, `first <item> <count>` lines only at the end repaired first, plus one build-material item per material-bearing shape part of the rift set for each end repaired, `charge <item>` lines (one consumed per
jump; relic_dust or quartz, a GUESS).

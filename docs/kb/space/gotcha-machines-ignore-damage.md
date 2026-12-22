---
id: space.gotcha-machines-ignore-damage
title: "Factory machines ignore Plot::damage: a destroyed machine keeps working"
kind: gotcha
area: space
topics: [machines, damage]
sources: ["src/engine/factory.cpp", "src/space/rocket.cpp:Rocket_DamagePart", "src/space/stationvolumes.h:Station_FindRooms", "#1004", "#1275"]
paths: [src/engine/factory.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
`Plot::damage` (part index, 0..1) is honoured by air sealing, settlement rooms, rocket thrust and repair, but `factory.cpp`
never reads it: a machine at damage 1 still runs. The ruling (#1004) is that destroyed parts stay attached but stop working
until repaired, so for factory machines this is a gap.

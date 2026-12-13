---
id: core.contract-engine-game-hooks
title: Engine code reaches the game through inline std::function hooks set in main.cpp
kind: contract
area: core
topics: [engine-boundary, hooks]
sources: ["src/engine/terraintool.h", "src/engine/factory.h", "src/engine/disassembly.h", "src/engine/trees.h:gTreeFelled", "src/space/combat.cpp:Combat_DropFor"]
paths: [src/engine/terraintool.h, src/engine/factory.h, src/engine/disassembly.h, src/engine/trees.h, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
The engine cannot call the game (`core.engine-boundary`). When an engine subsystem needs a world-side effect it exposes an
`inline std::function<...>` global in its header, and the game side assigns it, across src/space: main.cpp (gTreeFelled,
gPlantRequest), Host_Start in hostserver.cpp for host-session hooks (gFactoryDeliver at :3279, ConjuredField_SetSink(Host_BroadcastTerrainEdit)
at :3277, unregistered at :3521), gameui.cpp, magicdiscovery.cpp, researchgate.cpp and skillplay.cpp. Examples: `gSkillEvent`, `gRockFind`,
`gPlantRequest` in src/engine/terraintool.h; `gFactoryDeliver`, `gFactoryMade` in factory.h; `gDisassemblyExclude` in
disassembly.h; `gTreeFelled` in trees.h. Ground-level item drops are made by `Combat_DropFor` (src/space/combat.cpp), outside
the engine, so an engine-only job cannot drop items: add a hook. Chop yield comes from `TerrainTool_PlantDrops` (log count
from the chop size), not "exactly one log". A hook is unset in tests and scenarios that do not wire it: check for empty. Another instance: `Fluid::SetFocusSource` (src/engine/fluid.h, #3924), the engine-side focus-source setter the game assigns at start-up; fluid ticks run on job threads, so the engine gathers the focus data before submitting the job and the hook is never called off-thread.

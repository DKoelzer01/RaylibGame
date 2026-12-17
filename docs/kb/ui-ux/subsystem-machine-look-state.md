---
id: ui-ux.subsystem-machine-look-state
title: Machine looks, stall sounds and multiblock lamps all derive from Factory::StalledParts / UnpoweredParts
kind: subsystem
area: ui-ux
topics: ["multiplayer", "machines", "factory"]
sources: ["src/engine/factory.cpp:StalledParts", "src/engine/factory.h:UnpoweredParts", "src/space/hostserver.cpp", "src/space/machinemodels.cpp", "src/space/machinesounds.cpp", "src/space/multiblockmodels.cpp", "#2773", "#3914"]
paths: ["src/engine/factory.cpp", "src/engine/factory.h", "src/space/machinemodels.cpp", "src/space/machinesounds.cpp", "src/space/multiblockmodels.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

**Two Factory queries drive every machine's stalled state:** `Factory::StalledParts(bodyId, plotId)`
(part indices stopped for any reason) and `Factory::UnpoweredParts` — the subset stopped for no power
(#2773, the machine models' unpowered look; src/engine/factory.h). Offline both return empty. A joined
client is told the lists per plot: the host fills the `MsgMachineStates` fields from them, sorted
(src/space/hostserver.cpp; #3913/#3914).

**Readers:** the machine look (src/space/machinemodels.cpp reads both once per frame), the stall sound
(src/space/machinesounds.cpp), and the multiblock status lamps (src/space/multiblockmodels.cpp).

A new per-machine state that must reach joined clients rides these lists or a new message
(ui-ux.recipe-add-a-netmsg). A whole list replaces the plot's — the Factory unit test
"AJoinedClientHearsTheHostsStalledAndUnpoweredParts" pins that.

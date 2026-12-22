---
id: space.gotcha-machineact-insert-queues
title: MachineAct_Insert only queues; read results later, and count game seconds with GameFrameTime()
kind: gotcha
area: space
topics: [factory, playtester, simclock]
sources: ["src/space/machineact.cpp:MachineAct_Insert", "src/engine/world.h:GameFrameTime", "src/space/ptaction.cpp:PtAct_Step", "#372"]
paths: [src/space/machineact.cpp, src/space/machineact.h, src/engine/factory.cpp, src/engine/world.h, src/space/ptaction.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kb-factcheck
status: draft
---
Where the factory runs locally (single player, host), `MachineAct_Insert` (src/space/machineact.cpp) calls `Factory::Insert` (fuel:
`Factory::InsertFuel`), which only queues an item message for the factory thread: right after the call the machine has not taken the
items and no output exists. On a joined client it puts the items back into the inventory and sends the server a request.
`MachineAct_Extract` is likewise only queued or requested; the output reaches the inventory later. So an actor must wait and read
success from the inventory count: the playtester's insert verb (src/space/ptaction.cpp) waits 0.5 game seconds (10 factory ticks at
20 Hz) and reports a refusal if the items came back. A just-placed machine also reaches the factory thread later; the place verb
waits 3 frames (#372).

Count game seconds with `GameFrameTime()` (src/engine/world.h): the fixed step when `gFixedFrameTime` is set (`--fixed-dt`,
`--record`; the scenario harness passes one of them), else `GetFrameTime()`. Never std::chrono or the wall clock for game seconds.

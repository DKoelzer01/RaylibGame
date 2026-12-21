---
id: space.gotcha-machineact-insert-queues
title: MachineAct_Insert only queues; read results later, and count game seconds with GameFrameTime()
kind: gotcha
area: space
topics: [factory, playtester, simclock]
sources: ["src/space/machineact.cpp:MachineAct_Insert", "src/engine/world.h:GameFrameTime", "#372"]
paths: [src/space/machineact.cpp, src/space/machineact.h, src/engine/factory.cpp, src/engine/world.h]
confidence: doc-derived
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`MachineAct_Insert` (src/space/machineact.cpp) goes through `Factory::Insert`, which only queues an item message for the factory thread: right after
the call the items are not consumed and no output exists. `MachineAct_Extract` moves finished output into the inventory. So an actor must wait (about 10
factory ticks, 0.5 game seconds at 20 Hz) and read success from the inventory count changing (a refusal shows as the items coming back). The factory also
takes a just-placed machine on a later frame (#372): wait 3 frames after placing before touching it. (Tick figures: unverified.)

Wait with `GameFrameTime()` (src/engine/world.h): fixed 1/60 s under scenarios and simclock, else GetFrameTime(). Never std::chrono or the wall clock for game seconds.

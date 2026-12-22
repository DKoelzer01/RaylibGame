---
id: progression.contract-conduit-end-at-port
title: "Conduit_EndAtPort: a tube docks like a belt; cables and pipes use pipe-end geometry"
kind: contract
area: progression
topics: [conduit, tubes, ports]
sources: [src/engine/conduit.cpp:PortKindFits, src/engine/conduit.cpp:Conduit_EndAtPort, src/engine/conduit.cpp:Conduit_PipeEndAtPort, src/engine/conduit.h:ConduitPortDef, "#1695"]
paths: [src/engine/conduit.cpp, src/engine/conduit.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 e0103111 kb-batch-10
status: draft
---
**Contract.** `Conduit_EndAtPort` (src/engine/conduit.cpp) checks `PortKindFits` first - a Cable takes only PowerIn/PowerOut, a Belt **or a Tube** only ItemIn/ItemOut, a Pipe only FluidIn/FluidOut - then dispatches: **`Belt` and `Tube` -> `Conduit_BeltEndAtPort`** (#1695); every other kind -> `Conduit_PipeEndAtPort(end, next, run.size, port)`.

`Conduit_PipeEndAtPort` also requires the run's axis to equal the face's normal axis, `size <= port.maxSize`, and the run's block span to stay inside the port's cell.

**Ports.** `Conduit_MachinePorts`: every machine takes ItemIn on its four side faces (N E S W); each of powerIn/powerOut/fluidIn/fluidOut adds its port on all six faces. `ConduitPortDef` defaults (conduit.h): `u = v = 4`, `maxSize = 4`.

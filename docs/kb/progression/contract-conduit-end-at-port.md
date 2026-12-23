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
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: draft
---
**Contract.** `Conduit_EndAtPort` (src/engine/conduit.cpp) checks `PortKindFits` first - a Cable takes only PowerIn/PowerOut, a Belt **or a Tube** only ItemIn/ItemOut, a Pipe only FluidIn/FluidOut - then dispatches: **`Belt` and `Tube` -> `Conduit_BeltEndAtPort`** (#1695); every other kind -> `Conduit_PipeEndAtPort(end, next, run.size, port)`.

`Conduit_PipeEndAtPort` also requires the run's axis to equal the face's normal axis, `size <= port.maxSize`, and the run's block span to stay inside the port's cell.

**Ports.** Default ports (`Conduit_MachinePorts`): ItemIn on the four side faces (N E S W); each of powerIn/powerOut/fluidIn/fluidOut adds its port on all six faces. A port list declared in machines.txt's 7th column replaces the default whole, and a multiblock hatch takes ports by its kind (`HatchPorts`, src/engine/factory.cpp). `ConduitPortDef` defaults (conduit.h): `u = v = 4`, `maxSize = 4`.

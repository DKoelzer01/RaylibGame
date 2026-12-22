---
id: progression.contract-conduit-end-at-port
title: Conduit_EndAtPort: a tube takes item ports and pipe-end geometry
kind: contract
area: progression
topics: [conduit, tubes, ports]
sources: [src/engine/conduit.cpp:PortKindFits, src/engine/conduit.cpp:Conduit_EndAtPort, src/engine/conduit.cpp:Conduit_PipeEndAtPort, src/engine/conduit.h:ConduitPortDef]
paths: [src/engine/conduit.cpp, src/engine/conduit.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 9be6fe77 kb-progression-terrain-cards-3893d
status: draft
---
**Contract.** `Conduit_EndAtPort` (src/engine/conduit.cpp) checks `PortKindFits` first - a Cable takes only PowerIn/PowerOut, a Belt **or a Tube** only ItemIn/ItemOut, a Pipe only FluidIn/FluidOut - then dispatches: `Belt` -> `Conduit_BeltEndAtPort`; **every other kind -> `Conduit_PipeEndAtPort(end, next, run.size, port)`**. A tube connects like a pipe, not a belt.

`Conduit_PipeEndAtPort` also requires the run's axis to equal the face's normal axis, `size <= port.maxSize`, and the run's block span to stay inside the port's cell.

**Ports.** `Conduit_MachinePorts`: every machine takes ItemIn on its four side faces (N E S W); each of powerIn/powerOut/fluidIn/fluidOut adds its port on all six faces. `ConduitPortDef` defaults (conduit.h): `u = v = 4`, `maxSize = 4`.

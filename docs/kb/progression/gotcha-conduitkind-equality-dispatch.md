---
id: progression.gotcha-conduitkind-equality-dispatch
title: ConduitKind is never switched on: equality dispatch, and two places that would mistake a new kind
kind: gotcha
area: progression
topics: [conduit, tube, net]
sources: [src/engine/conduit.h:ConduitKind, src/engine/conduit.cpp:PortKindFits, src/engine/conduit.cpp:Conduit_ParseMaterials, src/engine/conduitnet.cpp:Conduit_BuildGraph, src/engine/netproto.cpp:NetRead(MsgBeltSnapshot), "#3811"]
paths: [src/engine/conduit.h, src/engine/conduit.cpp, src/engine/conduitnet.cpp, src/engine/netproto.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 123426a8 kb-belt-cards-redo-3893
status: draft
---
`ConduitKind` is `enum class ConduitKind : uint8_t { Cable, Pipe, Belt, Tube };` (`src/engine/conduit.h`). It is the
target of no `switch`; every dispatch is `==`, so adding an enumerator cannot trip `-Wswitch`: the compiler will not
list the spots to change.

**Spots #3811 changed by hand:** `kKindNames`, `ParseKind` and its error texts (`Conduit_ParseMaterials`,
`Conduit_LoadRuns`), `PortKindFits` (Belt or Tube -> ItemIn/ItemOut), the speed rule in `Conduit_ParseMaterials` (a
belt or a tube needs speed of at least 1). Other equality dispatches: `AddRunBlock`, `Conduit_ValidRun`,
`Conduit_Cost`, `Conduit_EndAtPort`, `Conduit_CheckPlace` (belt vs not-belt).

**Two places treat any non-Cable/non-Pipe kind as belt or pipe:** `Conduit_BuildGraph` (`src/engine/conduitnet.cpp`)
keys the graph by `c:` / `p:` / `b:` + material, so a Tube run shares a key with belts of the same material;
`NetRead(MsgBeltSnapshot)` (`src/engine/netproto.cpp`) drops the whole snapshot for a kind above
`ConduitKind::Tube`: a fifth kind cannot be networked until that bound rises. Tests:
`progression.test-map-conduit-unit`.

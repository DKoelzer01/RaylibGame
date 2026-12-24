---
id: progression.gotcha-conduitkind-equality-dispatch
title: "ConduitKind is never switched on: equality dispatch, and places that would mistake a new kind"
kind: gotcha
area: progression
topics: [conduit, tube, net]
sources: [src/engine/conduit.h:ConduitKind, src/engine/conduit.cpp:PortKindFits, src/engine/conduit.cpp:Conduit_ParseMaterials, src/engine/conduitnet.cpp:Conduit_BuildGraph, src/engine/netproto.cpp:NetRead(MsgBeltSnapshot), "#3811"]
paths: [src/engine/conduit.h, src/engine/conduit.cpp, src/engine/conduitnet.cpp, src/engine/netproto.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kb-progression1-factcheck
status: draft
---
`ConduitKind` is `enum class ConduitKind : uint8_t { Cable, Pipe, Belt, Tube };` (`src/engine/conduit.h`). It is the
target of no `switch`; dispatch is by `==`/`!=` comparisons, so adding an enumerator cannot trip `-Wswitch`: the compiler will not
list the spots to change.

**Spots in `conduit.cpp` that name Tube (#3811) include:** `kKindNames`, `ParseKind` and its error texts (`Conduit_ParseMaterials`,
`Conduit_LoadRuns`), `PortKindFits` (Belt or Tube -> ItemIn/ItemOut), the speed rule in `Conduit_ParseMaterials` (a
belt or a tube needs speed of at least 1). Other comparisons include `AddRunBlock`, `Conduit_ValidRun`,
`Conduit_Cost`, `Conduit_EndAtPort`, `Conduit_CheckPlace`, and code in `plots.cpp`, `factory.cpp`, `hostserver.cpp`, `netclient.cpp`,
`belttool.cpp` and `beltmodels.cpp`: grep `ConduitKind::`.

**Fall-throughs treat a kind they do not name as another:** `Conduit_BuildGraph` (`src/engine/conduitnet.cpp`) keys every
non-Cable, non-Pipe run `b:` + material; `Conduit_RunCapacity` (same file) gives a non-Belt, non-Cable kind the pipe `flow`;
`PortKindFits` falls through to fluid ports and `Conduit_EndAtPort` to the pipe end. Separately,
`NetRead(MsgBeltSnapshot)` (`src/engine/netproto.cpp`) drops the whole snapshot for a kind above
`ConduitKind::Tube`: a fifth kind cannot be networked until that bound rises. Tests:
`progression.test-map-conduit-unit`.

---
id: progression.gotcha-conduitkind-equality-dispatch
title: ConduitKind is never switched on: equality dispatch, and two places that would mistake a new kind
kind: gotcha
area: progression
topics: [conduit, tube, net]
sources: [src/engine/conduit.h:ConduitKind, src/engine/conduit.cpp:PortKindFits, src/engine/conduitnet.cpp, src/engine/netproto.cpp, "#3811"]
paths: [src/engine/conduit.h, src/engine/conduit.cpp, src/engine/conduitnet.cpp, src/engine/netproto.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 33c3f7b8 kb-review-6
status: draft
---
`ConduitKind` is now `enum class ConduitKind : uint8_t { Cable, Pipe, Belt, Tube };`
(`src/engine/conduit.h:35`, comment "Tube (#3811): parse and save only"). It is the target of no `switch`; every
dispatch is `==`, so adding an enumerator — Tube (#3811, merged): parse and save only, not networked — cannot trip
`-Wswitch`: the compiler will not list the spots to change.

**Spots #3811 changed by hand (all done now):** `kKindNames` (`conduit.cpp:86`, now includes "tube"), `ParseKind` and
its error texts (`conduit.cpp:120` and `506`, now accept tube), `PortKindFits` (`conduit.cpp:95`: Belt or Tube ->
ItemIn/ItemOut ports), the speed rule (`conduit.cpp:133` and `138`: a belt or a tube needs speed of at least 1), the
`LoadRuns` text. Other equality dispatches: `AddRunBlock`, `ValidRun`, `Cost`, `EndAtPort`, `CheckPlace`
(belt vs not-belt).

**Two places treat any non-Cable/non-Pipe kind as belt or pipe (still true today):**
`src/engine/conduitnet.cpp:63` builds the graph key `kind == ConduitKind::Cable ? "c:" : kind == ConduitKind::Pipe ?
"p:" : "b:"` + material, so a Tube run shares a key with belts of the same material; `src/engine/netproto.cpp:1405`
rejects `kind > (uint8_t)ConduitKind::Belt` on the wire, so a Tube run cannot be networked until that bound is raised.
Tests: `progression.test-map-conduit-unit`.

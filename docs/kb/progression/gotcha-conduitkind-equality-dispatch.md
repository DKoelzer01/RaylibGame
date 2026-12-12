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
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`ConduitKind` (`src/engine/conduit.h`: Cable, Pipe, Belt) is the target of no `switch`; every dispatch is `==`. So adding an
enumerator (the planned Tube, #3811) cannot trip `-Wswitch`: the compiler will not list the spots to change.

**Spots to change by hand:** `kKindNames` and the `ParseKind` bound in `conduit.cpp`, `PortKindFits` (Cable -> power,
Belt -> items, else fluid), the `LoadRuns` error text. Other equality dispatches: `AddRunBlock`, `ValidRun`, `Cost`,
`EndAtPort`, `CheckPlace` (belt vs not-belt).

**Two places treat any non-Cable/non-Pipe kind as belt or pipe:** `src/engine/conduitnet.cpp` builds the graph key as
"c:"/"p:"/"b:" + material, so a Tube run would share a key with belts of the same material; `src/engine/netproto.cpp`
rejects `kind > (uint8_t)ConduitKind::Belt` on the wire, so a Tube run cannot be networked until that bound is raised.
Tests: `progression.test-map-conduit-unit`.

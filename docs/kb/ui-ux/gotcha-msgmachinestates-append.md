---
id: ui-ux.gotcha-msgmachinestates-append
title: MsgMachineStates is aggregate-initialized positionally: append new fields at the struct's end
kind: gotcha
area: ui-ux
topics: ["multiplayer", "netproto"]
sources: ["src/engine/netproto.h:MsgMachineStates", "src/engine/netproto.cpp", "#3913", "#3914"]
paths: ["src/engine/netproto.h", "src/engine/netproto.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

`MsgMachineStates` (src/engine/netproto.h) is aggregate-initialized positionally in several places — the
host's per-message construction and netproto.cpp's round-trip tests (e.g. `MsgMachineStates a{ 9, 2,
{ 3, 5 }, ... }`). Appending new fields at the end (as #3913 did for `anvils`, #3914 for
`stalled`/`unpowered`) keeps every existing initializer compiling, because the new fields default to
empty vectors; inserting them in the middle silently shifts values.

Related: ui-ux.gotcha-netread-range-stale — a new count list capped at the same maximum as the existing
largest needs no extension of TheLargestValueEachSenderWritesReadsBack; a larger cap does.

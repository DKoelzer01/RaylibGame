---
id: ui-ux.invariant-protocol-bump-reservation
title: "Every wire layout change adds a protocol file under src/engine/protocol/"
kind: invariant
area: ui-ux
topics: [multiplayer, protocol, ci]
sources: [src/engine/protocol, cmake/net_protocol.cmake, src/engine/netproto.cpp:NetProtocolRefusalText, tools/ci/static_checks.sh, "#1480", "#2227", "#5619"]
paths: [src/engine/protocol, cmake/net_protocol.cmake, src/engine/netproto.h, tools/ci/static_checks.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 6ae662333 ui-ux-session
status: reviewed
---
Whenever a message's layout or a replicated id space (a new part type) changes, the PR adds
`src/engine/protocol/<issue>-<slug>.txt` (digits, then a-z, 0-9, `-`); its text says what changed. `kNetProtocol` is
generated from the file names, so there is no number to reserve or edit (#5619). Another change in the same PR or later
takes its own file; editing an old file's text does not change the value.

Static check 1 fails a NetMsg id change with no added file. It cannot see a layout change inside an existing message or
a new part type: add the file by hand. Static check 6 refuses a `kNetProtocol` literal and a badly named file.

**If broken:** two builds with different layouts but the same value connect and misread each other. (Different values:
`Hello` refuses, `NetReject::Protocol`; the text reads `server 162 (1a2b3), client 161 (9f0e1): the client is older`, or
`...: different build` when the counts are equal.)

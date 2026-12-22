---
id: ui-ux.contract-netbelt-wire
title: "The NetBelt request wire carries no kind byte; the belt snapshot does, and its decoder bounds it"
kind: contract
area: ui-ux
topics: ["multiplayer", "belts", "netproto"]
sources: ["src/engine/netproto.h:NetBelt", "src/space/hostserver.cpp:OnBeltRequest", "src/space/netclient.cpp:NetClient_ApplyBeltEdit", "src/space/belttool.cpp:BeltTool_Cost", "#1695"]
paths: ["src/engine/netproto.h", "src/space/hostserver.cpp", "src/space/netclient.cpp", "src/space/belttool.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-22 f2a87f10 coordinator-22
status: draft
---

`NetBelt` (src/engine/netproto.h, riding the belt ops `NetPartOp::BeltAdd`/`BeltRemove`) is
`{id, material, points}` — centreline corners in plot slots — with no kind and no size fields. The wire
template is ui-ux.contract-belt-request-template.

The host (`OnBeltRequest`, src/space/hostserver.cpp) and the client (`NetClient_ApplyBeltEdit` /
`NetClient_RequestBelt`, src/space/netclient.cpp) derive `ConduitRun.kind` and `.size` from
`Conduit_Materials()` (the material's entry in conduits.txt). **So a conduit kind that reuses
BeltAdd/BeltRemove needs no new op, and these requests need no layout change** — e.g. tubes (#1695: `kTubeMaterial` /
`kTubeVariant` in src/space/belttool.h).

**The belt snapshot is different.** `NetWrite(MsgBeltSnapshot)` writes each run's `ConduitKind` as a u8, and its `NetRead`
(src/engine/netproto.cpp) refuses a kind above `ConduitKind::Tube` (`run.size` outside 1 to 4 is refused too). A new
conduit kind that can appear in a plot's runs must raise that bound and bump `kNetProtocol` with a line in
tools/ci/protocol_reservations.txt (`ui-ux.invariant-protocol-bump-reservation`); Tube did so at protocol 117 (#1695).

Removal carries the id only; cost and refund are material-driven — `BeltTool_Cost` / `BeltTool_Item`
(src/space/belttool.cpp) look the run's material up in `Conduit_Materials()` (an empty material means the
conveyor) — so they already work for any conduit material.

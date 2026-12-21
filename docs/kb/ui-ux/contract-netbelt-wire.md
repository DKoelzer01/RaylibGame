---
id: ui-ux.contract-netbelt-wire
title: The NetBelt wire carries id, material and points only: new conduit kinds need no protocol bump
kind: contract
area: ui-ux
topics: ["multiplayer", "belts", "netproto"]
sources: ["src/engine/netproto.h:NetBelt", "src/space/hostserver.cpp:OnBeltRequest", "src/space/netclient.cpp:NetClient_ApplyBeltEdit", "src/space/belttool.cpp:BeltTool_Cost", "#1695"]
paths: ["src/engine/netproto.h", "src/space/hostserver.cpp", "src/space/netclient.cpp", "src/space/belttool.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

`NetBelt` (src/engine/netproto.h, riding the belt ops `NetPartOp::BeltAdd`/`BeltRemove`) is
`{id, material, points}` — centreline corners in plot slots — with no kind and no size fields. The wire
template is ui-ux.contract-belt-request-template.

The host (`OnBeltRequest`, src/space/hostserver.cpp) and the client (`NetClient_ApplyBeltEdit` /
`NetClient_RequestBelt`, src/space/netclient.cpp) derive `ConduitRun.kind` and `.size` from
`Conduit_Materials()` (the material's entry in conduits.txt). **So a conduit kind that reuses
BeltAdd/BeltRemove needs no kNetProtocol bump and no new op** — e.g. tubes (#1695: `kTubeMaterial` /
`kTubeVariant` in src/space/belttool.h).

Removal carries the id only; cost and refund are material-driven — `BeltTool_Cost` / `BeltTool_Item`
(src/space/belttool.cpp) look the run's material up in `Conduit_Materials()` (an empty material means the
conveyor) — so they already work for any conduit material.

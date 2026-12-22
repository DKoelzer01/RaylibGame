---
id: ui-ux.contract-terrain-edit-requests
title: "Contract - player terrain edits: the client asks, the host checks, everyone applies"
kind: contract
area: ui-ux
topics: [multiplayer, netcode, terrain, claims]
sources: [src/engine/netproto.h:MsgEditRequest, src/engine/netproto.h:MsgTerrainEdit, src/space/hostserver.cpp:OnEditRequest, "#329", "#343"]
paths: [src/engine/netproto.h, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 714cae09 coordinator-19
status: draft
---
A joined client does not edit terrain itself: it sends `MsgEditRequest` (`NetEditKind { Dig, Place, Till }`, body NetId, body-local hit and centre, radius, filler item).

`hostserver.cpp:OnEditRequest` checks, against its own copy of the player: the body, reach from the eye, that the field is editable there, another team's claim (#343), the tool in the loadout and its dig rule, the sphere's radius and offset, the stroke rate, and for a place the item cost. It then applies the edit, sends `MsgTerrainEdit` to every joined client (the asker too, so all apply the same edits in the same order) and the inventory deltas to the asker. `session` / `seq` 0 in `MsgTerrainEdit` marks an edit of the server's own.

A refusal is `MsgEditRefused` with a `NetEditRefusal` (Reach, Rate, Tool, Cost, Body, Mantle, Shape, Claim) and changes nothing.

A new player-driven terrain feature (a placed charge, blasting) goes through this request or adds its own with the same checks: the claim check lives in the host's handler, so an edit applied by another path does not get it.

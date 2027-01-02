---
id: progression.gotcha-belt-snapshot-wire-asymmetric
title: "Belt wire asymmetry: the snapshot carries kind and size; the belt edit carries neither"
kind: gotcha
area: progression
topics: [belt, conduit, tube, net]
sources: [src/engine/netproto.cpp, src/engine/factory.cpp:BuildBelts, src/engine/factory.cpp:PublishBelts, src/space/hostserver.cpp:OnBeltRequest, src/space/netclient.cpp:NetClient_ApplyBeltEdit, "#1695"]
paths: [src/engine/netproto.cpp, src/engine/factory.cpp, src/space/hostserver.cpp, src/space/netclient.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
status: draft
---

Belt data crosses the wire two ways. The snapshot path is symmetric: NetWrite/NetRead for MsgBeltSnapshot (src/engine/netproto.cpp) carry each run's kind and size verbatim; the reader rejects kind above ConduitKind::Tube or size outside 1..4. BuildBelts (src/engine/factory.cpp) admits Belt runs only, and PublishBelts copies s.runs = ps.beltRuns into a requested snapshot, and the tube lines ride beside it in `tubeRuns` / `tubes` (#3814: the same messages, epoch and resync; a step also carries tube wakes, loads with destinations and Tube_Step's yes answers, `TubeSync_Step` / `TubeSync_Replay` in beltsync.h; a joined client draws belts and tubes from the replica through `Factory::ReplicaItems`). The edit path is the reverse: a belt edit in MsgPlotEdit carries neither kind nor size. Host OnBeltRequest (src/space/hostserver.cpp) derives both from Conduit_Materials(): an unknown material, or one whose kind is not Belt or Tube, is refused with RefusePart and NetPartRefusal::Kind; the research gate applies by run.kind; size is derived (kTubeWidth or kBeltWidth), never read from the wire. The client mirrors it: NetClient_ApplyBeltEdit (src/space/netclient.cpp) derives kind and size from the catalog (#1695). Do not add kind/size fields to the edit message; both sides derive them.

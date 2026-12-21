---
id: core.gotcha-netsync-plots-blob-vs-netpart
title: "Joiners receive plots as Plots sync blobs: an additive plot save-format change needs no NetPart or kNetProtocol change"
kind: gotcha
area: core
topics: [netcode, saves, plots]
sources: [src/engine/netproto.h:NetSyncKind, src/engine/netproto.h:NetPart, src/space/netclient.cpp:Plots_Blob, src/space/hostserver.cpp, "#776", "#330"]
paths: [src/engine/netproto.h, src/space/netclient.cpp, src/engine/plots.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893zu
status: draft
---

Join sync (#776) snapshots a body's edits and ships them per NetSyncKind (src/engine/netproto.h: Region = 0, Plots = 1). The Plots payload is Plots_Blob (src/space/netclient.cpp): it writes the PlotSet through PlotSet::save to a temp file and sends those bytes, so an additive plot save-format change (a new tag or field in PlotSet::save) reaches joining clients without a protocol change. NetPart (src/engine/netproto.h) carries live part edits only - type, x, y, z, orient, material - through MsgPartRequest and MsgPlotEdit; a per-part field matters on the wire when clients place or edit parts live. Before reserving a kNetProtocol number for a part field, check whether the Plots blob already covers it. Tag ladder: core.gotcha-plot-save-tags.

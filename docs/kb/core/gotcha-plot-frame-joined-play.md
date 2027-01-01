---
id: core.gotcha-plot-frame-joined-play
title: "Joined play has no player-facing plot frame: NewPlot carries only the anchor"
kind: gotcha
area: core
topics: [multiplayer, plots, frames]
sources: ["src/space/hostserver.cpp", "src/space/netclient.cpp", "src/engine/plots.cpp:PlotSet::createAt"]
paths: [src/engine/netproto.h, src/space/netclient.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-5495
status: draft
---
`NetPartOp::NewPlot` carries only the anchor. The server makes the plot with `PlotSet::found(anchor)` (hostserver.cpp) and clients with
`createAt(id, anchor)` (netclient.cpp), both cardinal, so joined play has no player-facing frame (buildtool.cpp leaves facing empty when
joined). Carrying a heading needs a protocol change. Test `PlotSetFrame.JoinedNewPlotIsCardinalOnServerAndClient`.
A rotated single-player frame does survive save and load (test
`PlotSetFrame.FacingSurvivesSaveLoadAndOldSavesLoadCardinal`).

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
verified: 2026-12-22 1bfc52a7 kb-review
status: draft
---
`NetPartOp::NewPlot` carries only the anchor. The server makes the plot with `plotFor(anchor, 0, true)` and clients with
`createAt(id, anchor)`, both cardinal, so joined play has no player-facing frame (buildtool.cpp leaves facing empty when
joined). Carrying a heading needs a protocol change. Test `PlotSetFrame.JoinedNewPlotIsCardinalOnServerAndClient`.
Save/load side: `core.gotcha-plot-frame-not-persisted`.

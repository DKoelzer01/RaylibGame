---
id: core.gotcha-plot-frame-save
title: PlotSet saves a plot's frame only when it is not the cardinal one
kind: gotcha
area: core
topics: [saves, plots, frames, multiplayer]
sources: ["src/engine/plots.cpp:PlotSet::save", "src/engine/plots.cpp:PlotSet::load", "src/engine/plots.cpp:PlotSet::createAt", "src/engine/plots.cpp:FrameIsCardinal", "#1771"]
paths: [src/engine/plots.cpp, src/engine/plots.h]
confidence: code-verified
supersedes: [core.gotcha-plot-frame-not-persisted]
verified: 2026-12-22 83a98d1e kbw-water-3893
status: draft
---
The cardinal frame comes from the origin: up = normalize(origin), east = (0,1,0) x up (fallback (1,0,0) when shorter
than 0.1), north = up x east. `PlotSet::createAt` makes another frame only when given a `facing` with a horizontal part
of length 0.1 or more.

`PlotSet::save` writes a `frame ex ey ez nx ny nz` line (`%.9g`) after the header of each plot that differs from
cardinal by more than 0.001 in a component, under tag plots12 (plots14 with free decor). `PlotSet::load` rebuilds the
cardinal frame, then takes the stored line; a non-finite one, or a vector length outside 0.5-1.5, keeps cardinal.

Trap: joined play has no rotated frames. A joined client calls `createAt(id, anchor)` with no facing, and the server's
`plotFor(anchor, 0, true)` path passes none, so both make the cardinal frame. A feature that rotates plots there must
send the frame or facing. See core.gotcha-plot-save-tags and core.gotcha-plot-frame-left-handed.

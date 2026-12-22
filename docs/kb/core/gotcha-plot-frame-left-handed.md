---
id: core.gotcha-plot-frame-left-handed
title: "Hand-written plot frames: north = up x east is the convention; north = {0,0,1} is the mirror"
kind: gotcha
area: core
topics: [plots, frames, tests]
sources: ["src/engine/plotfar.cpp", "src/engine/plots.cpp:PlotSet::createAt", "src/engine/plots.cpp:PlotSet::load", "src/space/rocket.cpp", "#1771"]
paths: [src/engine/plots.cpp, src/engine/plotfar.cpp, src/space/rocket.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 976d6569 kb-core-cards-3893h
status: draft
---
The plot-frame convention is north = up x east (left-handed): src/engine/plotfar.cpp comments the frame "Left-handed frame: north = up x east" and sets f.north = {0,0,-1}. PlotSet::createAt with no facing, and PlotSet::load for a plot with no stored frame line (src/engine/plots.cpp), build the frame from the origin: up = normalize(origin), east = (0,1,0) x up with the fallback (1,0,0) when its length is under 0.1, north = up x east. At origin (0,100,0) that gives the cardinal frame east=(1,0,0), north=(0,0,-1). Many unit tests hand-write plot->north = {0,0,1} (the plots.cpp and audioscene.cpp tests among them): that is the negation of the cardinal north, so east x up = {0,0,1} gives a right-handed frame. Rule: when hand-writing a Plot frame in a test, use north = up x east (at (0,100,0): {0,0,-1}), not {0,0,1}; src/space/rocket.cpp already hand-writes north = {0,0,-1}. See core.gotcha-plot-frame-save.

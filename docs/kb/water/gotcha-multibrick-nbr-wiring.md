---
id: water.gotcha-multibrick-nbr-wiring
title: A hand-built multi-brick bench scene must wire nbr[6] itself
kind: gotcha
area: water
topics: [fluids, testing, cpu-tick, sites-bricks]
sources: [src/engine/fluid.cpp:Site::ensure, src/engine/fluid.cpp:BenchScene, "#747"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
verified: 2026-12-13 kb-light-water-core-cards-3893e
status: draft
---
**Site::ensure** (fluid.cpp) is the only place that fills a site brick's nbr[6]: on allocation it wires all six faces in both directions over d[6][3] = {(-1,0,0), (1,0,0), (0,-1,0), (0,1,0), (0,0,-1), (0,0,1)} in (bi, bj, bk) - face 0 west, 1 east, 2 south, 3 north, 4 down, 5 up - with `b->nbr[f] = o` and `o->nbr[f ^ 1] = b`, sets `Site::cpuNbrDirty` and queues the brick in pending.

**A scene built by hand** (bricks written directly into the site, no Classify and no ensure - the BenchScene pattern) gets no neighbour wiring for free: wire the faces yourself after every brick is in place, with the same f / f ^ 1 pairing, and set cpuNbrDirty - a host write into nbr without it silently steps the OLD values (`water.gotcha-cpu-rig-pitfalls`). Otherwise CpuTick sees isolated bricks and water never flows between them.

**BenchScene** wires only the grid's horizontal faces (nbr[1]/[0] east-west, nbr[3]/[2] north-south); a single-layer bench has no vertical neighbours. Edge bricks keep a null nbr on the outward face - an open boundary that does not drain (`water.invariant-cpu-bench-exact-conservation`).

**Set ready = true and active = true** on every brick: the CPU gate is ready && active.

`water.gotcha-cpu-rig-pitfalls` covers the single-brick rig (no neighbours to wire); this is the multi-brick case. Precedent: the unit test FluidCpuSteady.ChannelFlowTurnsSteadyAndClears.

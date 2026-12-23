---
id: water.gotcha-multibrick-nbr-wiring
title: A hand-built multi-brick bench scene must wire nbr[6] itself
kind: gotcha
area: water
topics: [fluids, testing, cpu-tick, sites-bricks]
sources: [src/engine/fluid.cpp:Site::ensure, src/engine/fluid.cpp:BenchScene, "#747"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-3893-g2
status: draft
---
In the sim, **Site::ensure** and **Fluid::Restore** (which rebuilds the wiring the same way) set a site brick's nbr[6]; the bench scenes wire theirs by hand. On allocation `ensure` wires all six faces in both directions over d[6][3] = {(-1,0,0), (1,0,0), (0,-1,0), (0,1,0), (0,0,-1), (0,0,1)} in (bi, bj, bk) - face 0 west, 1 east, 2 south, 3 north, 4 down, 5 up - with `b->nbr[f] = o` and `o->nbr[f ^ 1] = b`, sets the file-static `cpuNbrDirty` (read only on the persistent-slot path, where it triggers the cpuGrid.nbr rebuild) and queues the brick in pending.

**A scene built by hand** (bricks put directly into the site with no ensure - the BenchScene pattern, which still calls Classify) gets no neighbour wiring for free: wire the faces yourself after every brick is in place, with the same f / f ^ 1 pairing (BenchScene does not touch cpuNbrDirty; on the persistent-slot path (RAYLIBGAME_CPU_SLOTS) giving a brick a new slot sets it, but rewiring bricks that already hold slots does not). Otherwise CpuTick sees isolated bricks and water never flows between them.

**BenchScene** wires only the grid's horizontal faces (nbr[1]/[0] east-west, nbr[3]/[2] north-south); a single-layer bench has no vertical neighbours. Edge bricks keep a null nbr on the outward face - nothing flows out through it (see `water.subsystem-cpu-bench-harness`).

**Set ready = true and active = true** on every brick: the CPU gate is ready && active.

`water.gotcha-cpu-rig-pitfalls` covers the single-brick rig (no neighbours to wire); this is the multi-brick case (`water.recipe-fluid-cpu-tick-rig` has the wiring step). Precedent: the FluidCpuBench unit tests (e.g. SceneVolumeConservedOver50Ticks) run BenchScene's hand-wired grid.

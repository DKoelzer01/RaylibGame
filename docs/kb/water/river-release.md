---
id: water.river-release
title: Released river reaches: how a dam or a dig turns river water into simulated water
kind: subsystem
area: water
topics: [rivers, dams, springs]
sources: [src/engine/fluid.cpp:MaybeRelease, src/engine/fluid.cpp:Classify, src/engine/fluid.cpp:UpdateRiverFlow, src/engine/fluid.h:Fluid::OnTerrainEdit, src/engine/world.cpp:RiverCurrent, "#361", "#432", "#645", "#656", "#1504", "#2205"]
paths: [src/engine/fluid.cpp, src/engine/rivers.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
A river is infinite generated water. When ground is **added** into it (`Fluid::OnTerrainEdit(..., adds = true)`, sent by
`ApplyTerrainEdits` in `src/engine/world.cpp` for a non-carving edit with positive strength), `MaybeRelease` releases
that reach (#361):
- only rivers (`waterSourceAt(...).kind == 1`), only if the edit reaches down to the water level, and not within 0.6
  radius of an existing release;
- a `Site::Release` of radius `kReleaseMetres` = 40 m around the edit; its bricks are made and reclassified;
- inside the radius river cells become ordinary water (`kDug`), not sources;
- the **upstream edge** is a ring of springs with a head 3 m over each column's own level; together they add the
  reach's natural discharge `natQ` = max(1, min(0.25 x width, 40, width x depth)) m^3/s (#432);
- the **downstream edge** is a sink (`kSource | kStatic | kSink`) held at the generated level; what it takes in is
  counted (`Site::Release::sinkUnits`; the kernels' per-slot buffer is `sinkOut`).
  The kernels count and clamp a cell only when it carries BOTH kSource and kSink: sinkOut takes the net (nf - TG(c))
  only when (fl & (SOURCE|SINK)) == (SOURCE|SINK), and the SOURCE clamp (nf = TG(c)) is what holds the fill at the
  target every substep (fluidkernel.cpp:826-827 column path, 895-896 face path); a kSink cell without kSource
  silently does nothing.

**River flow below (#656, `UpdateRiverFlow`).** Once per wall second, bake-native networks only: the sink's intake
against the springs' output gives a `share` (smoothed 0.3). Share over 0.6 = natural flow (`clearReachFlow`); else the
link below gets `setReachFlow(piece, share / 0.6)`. So a dam that holds the river dries it downstream; removed, it
comes back. Spring output follows the upstream link's flow.

Bricks in a reach carry `Brick::reach` and are saved even when dry. Springs keep the job running while everything else
sleeps (`SpringWants`, #645). A water take inside a release radius is free (river water is infinite there), per cell.

`Fluid::ReleasedReaches()`, `ReleaseInflowScale()`, `ReleasedNaturalFlow()` are test readouts. The current of
*unsimulated* river water is `RiverCurrent` (world.h); of simulated water, `Fluid::FlowAt`.

**Known weak spots (open, read 2026-12-04):**
- #1504 (wide river dig never settles): a dig into a wide river floods and never sleeps; the step cost was ~7x.
- #2205 (dam bench fails on staging): the pool holds 0.74 m over the crest, 1.68 H where the bench allows 1.5 H; the
  cause is not found (see `water.deadend-dam-channel-fade`).
- #968 (CPU and GPU diverge on a released reach): informational in `tools/ci/known_failures.txt`.

Do not: skip a take for a whole reach brick (#1678 made oil and pit water infinite; the skip is per cell and water
only); assume a released reach reaches equilibrium and sleeps.

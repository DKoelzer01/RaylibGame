---
id: progression.gotcha-contraption-no-jam-field
title: Contraption has no jam field; read jam from RotationLookAt
kind: gotcha
area: progression
topics: [contraption, rotation, jam, diagnostics]
sources: [src/engine/contraption.h:Contraption, src/engine/factory.h:RotationView, src/engine/factory.cpp:Factory::RotationAt, src/engine/factory.cpp:Factory::RotationLookAt, src/space/buildtool.cpp]
paths: [src/engine/contraption.h, src/engine/factory.h, src/engine/factory.cpp, src/space/buildtool.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-28 701cb44bc coordinator-24
status: draft
---
`src/engine/contraption.h:Contraption` exposes `state`, `progress`, `rate` and `budgetHeld`, but no jam field. A rotation network's jam appears as `RotationView.jam`, alongside `rpm` and `status`. Diagnostics for a looked-at part should read `Factory::RotationLookAt` (`src/engine/factory.cpp`), not the `Contraption` record; it delegates to `Factory::RotationAt` only where the sim is local, and a joined client gets the jam from `MachineView.rotJam` (`src/engine/factory.h`), since a client has no plots of its own. `src/space/buildtool.cpp` shows the jam from `Factory::RotationLookAt`'s view when one is present. Do not add a parallel jam field to `Contraption` for display purposes.

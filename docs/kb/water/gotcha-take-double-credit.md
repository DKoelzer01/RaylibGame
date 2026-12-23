---
id: water.gotcha-take-double-credit
title: Two takes before the next publish were both paid in full
kind: gotcha
area: water
topics: [fluids, take, bucket, pump, conservation]
sources: [src/engine/fluid.cpp:Fluid::Take, src/engine/fluid.cpp:pendingTakes, "#1677", "#1678"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 031bbbcc kb-factcheck-water5-3893
status: reviewed
---
Symptom: water made from nothing. Two buckets or a pump taking twice from one small pool within a tick each got the
full amount.

Cause: `Fluid::Take` answers at once from the published snapshot, but the take itself is a command applied at the next
step. Until that step publishes, the snapshot still shows the water.

Fix in place (#1677): each take reserves its amount in `pendingTakes` (under `cmdMx`) until the step that applied it has
published; a later take near it subtracts the reserved amounts first.

What to do: any new code that removes fluid must go through `Fluid::Take` and use its **return value** (what will be
taken), never "what `WaterAt` said". The same class of bug: #1678 (take never decrements cells of reach bricks) made oil
and pit water inside a released reach infinite, because a skip was per brick, not per cell.

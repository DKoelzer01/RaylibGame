---
id: water.gotcha-reclassify-hash-order
title: River reclassification queues bricks in unordered_map order, and classification is paced
kind: gotcha
area: water
topics: [fluids, lockstep, determinism, rivers]
sources: [src/engine/fluid.cpp:UpdateRiverFlow, src/engine/fluid.cpp:InitPace, src/engine/fluid.cpp:FlushEnsures, "#333"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-water-3893
status: draft
---
`UpdateRiverFlow` walks `Site::bricks` (an `unordered_map`) and `push_front`s the bricks to reclassify onto `Site::pending`, so their queue order is the map's iteration order, which the C++ standard leaves unspecified. The step job classifies only `InitPace(queued)` bricks a step: with more queued than that, this order decides which are ready first. `StateHash` sorts keys and `FlushEnsures` sorts its requests; this path does not.

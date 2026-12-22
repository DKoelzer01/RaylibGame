---
id: water.gotcha-publishbrick-worker-threads
title: "publishBrick runs on worker threads: collect output, print after the parallel block"
kind: gotcha
area: water
topics: [fluids, jobs, diagnostics, publish]
sources: [src/engine/fluid.cpp:publishBrick, src/engine/fluid.cpp:PubOut, src/engine/fluid.cpp:FluidDiagBrick, src/engine/jobsystem.h:ParallelParts, "#3895", "#1671"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 031bbbcc kb-factcheck-water5-3893
status: draft
---
Symptom: per-brick publish diagnostics arrive interleaved or out of brick order. Cause: the CPU publish pass runs
`publishBrick` through `ParallelParts(WorldJobs(), parts, ...)` (src/engine/fluid.cpp), on pool workers and the calling
thread, `parts` shares up to `CpuThreads()`, then merges the `PubOut` results sequentially. A worker printing to stdout races the
others on the stream.

Do: inside the lambda write into that brick's own `PubOut` buffer (as `PubOut::diag` does, filled by
`FluidDiagBrick`), and print after the `ParallelParts` block, walking `outs` in order (src/engine/fluid.cpp:publishBrick).

Second trap: `publishBrick` early-returns when nothing changed (`!b.changed && !movedFlip && !flowRedraw`), so a hook
placed after that return misses every unchanged brick. Put it before the film-dry pass, where the gates still see the
fill it sees (#3895).

---
id: core.gotcha-profiler-zone-mean-per-call
title: A profiler zone's mean_ms is per call over all threads, not per frame
kind: gotcha
area: core
topics: [perf, profiler]
sources: ["src/engine/profiler.cpp:Profiler_ZoneMeanMs", "src/engine/profiler.cpp:Profiler_SummaryJson", "kb proposal 2072"]
paths: [src/engine/profiler.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 222c0466 kb-batch-6
status: draft
---
`Profiler_ZoneMeanMs(name)` and a zone's `mean_ms` in the summary JSON are total time divided by the number of calls, summed over every thread that records the zone. A zone called many times a frame therefore looks small, and a zone recorded on job workers is worker CPU time, not main-thread frame time (worker zones can add up past the frame).

For a cost per frame read `per_frame_ms` in the summary JSON (total time divided by frames). For what a `cpu:<mark>` zone covers see core.gotcha-gputimer-fluid-segment.

---
id: core.contract-profiler-zone-percentiles
title: The profiler's public per-zone queries are mean and max only; percentiles exist internally
kind: contract
area: core
topics: [profiler, testing, perf]
sources: [src/engine/profiler.h, src/engine/profiler.cpp:Profiler_SummaryJson, tests/scenarios/perf_water_flow.cpp, "#697"]
paths: [src/engine/profiler.h, src/engine/profiler.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893zk
status: draft
---

src/engine/profiler.h exposes exactly three public readers of per-zone statistics: Profiler_Reset(), Profiler_ZoneMeanMs(name) and Profiler_ZoneMaxMs(name). Per-zone p50/p95/p99 exist only internally: the log2 histogram is logged, and Profiler_SummaryJson() writes the per-zone percentiles, with no public accessor for them. A test or scenario that wants a median of a zone cannot get one without a src change; the practical substitute is mean plus max over the window - tests/scenarios/perf_water_flow.cpp reads Profiler_ZoneMeanMs and Profiler_ZoneMaxMs for the gpu:water pass. The headless zone-assert recipe is core.recipe-profiler-zone-test.

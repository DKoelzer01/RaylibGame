---
id: core.recipe-profiler-zone-test
title: "Assert a PROFILE_SCOPE zone headlessly: enable, run, PROFILE_FRAME, read Profiler_ZoneMeanMs"
kind: recipe
area: core
topics: [profiler, testing, perf]
sources: [src/engine/profiler.h, src/engine/profiler.cpp:Profiler_Enable, src/engine/profiler.cpp:Profiler_Reset, src/engine/profiler.cpp:Profiler_ZoneMeanMs, "#1795", "#871", "src/engine/profiler.cpp:Profiler_Counter"]
paths: [src/engine/profiler.h, src/engine/profiler.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-core-cards-3893zx
status: draft
---

The profiler (src/engine/profiler.h) records PROFILE_SCOPE zones into fixed per-thread rings; off by default, a zone then costs one branch. It is on with RAYLIBGAME_PROFILE=1 (AutoEnable in profiler.cpp; scenarios enable it unless the env is 0, src/space/scenario.cpp) or Profiler_Enable(true) (with TRACY_ENABLE it is a no-op and Profiler_ZoneMeanMs / ZoneMaxMs always return -1, so such a test cannot pass in a Tracy build, #871). The main thread drains the rings into per-zone stats at each Prof::Frame() (the PROFILE_FRAME() macro): a recorded zone is invisible to Profiler_ZoneMeanMs until then. Profiler_ZoneMeanMs / Profiler_ZoneMaxMs give the mean / longest since the last reset, and -1 when the profiler is off, the zone is unseen, or its count is 0. Profiler_Reset() drops what the rings hold and clears the stats, counters and hitches.

To assert a new zone is recorded, in a headless unit test:
1. Put the test in the unit-test block of the source file that owns the zone (the ifdef guard at the end of the file, e.g. src/engine/plots.cpp); tests/unit/ holds only helpers.
2. Profiler_Enable(true); Profiler_Reset();
3. Run the code path once: every PROFILE_SCOPE that runs records an event, however short (count goes up by 1; inferred from Prof::Record, not run).
4. Call PROFILE_FRAME() to drain the rings.
5. Assert Profiler_ZoneMeanMs("zone name") >= 0.0; -1 means unseen.
6. Clean up: Profiler_Enable(false); Profiler_Reset().

Working example: ZonesFromThreadsReachTheSummary in profiler.cpp's unit-test block (enable, reset, Prof::Frame, zones from two threads, Prof::Frame, read Profiler_SummaryJson); test zone names are prefixed "unit/".

Traps: Profiler_Enable(true) busy-waits about 2 ms on the first enable to estimate the tick rate - never per frame. Never read a zone before a PROFILE_FRAME, and never confuse -1 (off/unseen) with a 0 ms zone. Gputimer passes appear as "cpu:NAME" / "gpu:NAME" zones (core.gotcha-gputimer-fluid-segment).

The box and dirty maintenance methods of Plot (growBox, shrinkBox, rebuildBox, markDirty, updateMicro in src/engine/plots.h) are private, with `friend class PlotSet`: a test that calls them directly does not compile - the build fails with an access error. Tests reach these zones through the public callers: Plot::place and Plot::remove both call markDirty (zone "plot markDirty"), Plot::retype also calls markDirty, and Plot::remove calls shrinkBox per cell (zone "plot shrinkBox"). Plot::rebuildBox has no call site in src/, tests/ or tools/ - declaration, definition and comments only - so its zone "plot rebuildBox" records nothing. Plot::updateMicro (zone "plot micro") has a single caller, Plot::draw, so its zone is reached only through draw (the GL path), not headlessly.

**Counters.** `Profiler_Counter(name, value)` (src/engine/profiler.h) records a named number, normally once per frame at the end of the section that owns it (example: the fluid and chunk counters in src/space/scenario.cpp). It does nothing when the profiler is off or under TRACY_ENABLE. Counters appear in `Profiler_SummaryJson` (`mean`, `max`, `last`) and the session .txt, not in `Profiler_PrintSummary`. To assert one headlessly: enable, reset, `Prof::Frame()`, record, `Prof::Frame()`, then find the exact string in the JSON (`ZonesFromThreadsReachTheSummary`).

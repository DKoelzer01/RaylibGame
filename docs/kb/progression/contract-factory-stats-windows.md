---
id: progression.contract-factory-stats-windows
title: Factory stats windows roll per factory second; throughput milestones read the Hour window's buckets
kind: contract
area: progression
topics: [factory, statistics, research, researchgate]
sources: [src/engine/factory.cpp:StatsView, src/engine/factory.h:StatLine, src/space/researchgate.cpp:CheckThroughput, src/space/researchgate.cpp:ResearchGate_ThroughputMet, "#1271"]
paths: [src/engine/factory.cpp, src/engine/factory.h, src/space/researchgate.cpp, tests/scenarios/factory_stats.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: draft
---
**Contract.** Factory stats roll once per factory second (factory.cpp stats header): the Minute window holds per-second buckets, Hour per-minute buckets, TenHours per-10-minute buckets; the bucket count per window is `kStatBuckets` (factory.cpp). `Factory::StatsView(StatWindow)` returns a `FactoryStatsView` (src/engine/factory.h) of per-item `StatLine`s summed over the plots in scope (`onePlot` narrows to one plot); `madeSpark` / `usedSpark` hold the window's buckets, oldest first. A window not yet filled falls back to a shorter one, reported in the view's `window` (Hour to Minute until 60 factory seconds have run, TenHours to Hour until 600); `coveredMinutes` = filled buckets x minutes per bucket.

**Throughput milestones.** `CheckThroughput` (src/space/researchgate.cpp) runs only from `ResearchGate_Update`: net clients are skipped, the update is gated at 0.5 sim s, and CheckThroughput itself fires at most every 10 sim s and only while `ResearchGate_On()`; the update is called from the world step (src/space/main.cpp). It reads `StatsView(StatWindow::Hour)` and marks an unfinished milestone line done (`Mark` records {tier, line index} in the team's `milestoneDone`) when `coveredMinutes >= o.minutes` and `ResearchGate_ThroughputMet(sl.madeSpark, o.count, o.minutes)` passes. The team is the one pinned by `ResearchGate_SelectTeam`, else the research tab's team (`ResearchTab_Team`).

**Gotcha.** `ResearchGate_ThroughputMet` consumes the last `minutes` entries of `madeSpark`: it needs at least `minutes` filled buckets, every one at least 80% of the per-minute target, and the mean at least the target - so a scenario deadline must allow one full CheckThroughput cadence after the stats cover the window. `ResearchGate_Update` builds the recipe-lock list only when `!terrainTool.creative` ("creative: every machine recipe"): a gate-on scenario with an empty research team must keep `terrainTool.creative = true` (tests/scenarios/factory_stats.cpp does), or `Factory::SetLockedOutputs` locks every recipe a node names and the line stops producing.

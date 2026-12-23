---
id: progression.gotcha-checkthroughput-needs-running-sim
title: CheckThroughput reads Factory::StatsView, so a throughput milestone can never be marked in a bare unit test
kind: gotcha
area: progression
topics: [research, tests, factory]
sources: [src/space/researchgate.cpp:CheckThroughput, src/engine/factory.h:Factory::StatsView, "#1271"]
paths: [src/space/researchgate.cpp, src/engine/factory.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
status: draft
---
**Trap.** `CheckThroughput()` (src/space/researchgate.cpp) reads `Factory::StatsView(StatWindow::Hour)` (src/engine/factory.h, returns `FactoryStatsView`) and marks a line only when the covered minutes reach the option's minutes and `ResearchGate_ThroughputMet` holds. StatsView needs a running sim with plots: in a bare unit test there is no sim, so `CheckThroughput` cannot mark a `throughput` milestone line there. It runs every 10 s from `ResearchGate_Update`, not on a joined client and only with the gate on (#1271 L6b-2).

**So** do not unit-test the throughput mark without a sim. Test milestone marking on the sim-free paths instead: `ResearchGate_MarkBuild` and its test TEST(ResearchGate, SwitchedTierOutsideTheOldBoundsMarksItsBuildLine).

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
verified: 2026-12-13 75a02bd6 p2-3893-batch2
status: draft
---
**Trap.** The file-local `CheckThroughput()` (src/space/researchgate.cpp:376) reads `Factory::StatsView(StatWindow::Hour)` (:385; declared src/engine/factory.h:152, returns `FactoryStatsView` factory.h:124) and compares covered minutes against `ResearchGate_ThroughputMet` (:365, used at :391). StatsView needs a running sim with plots: in a bare unit test there is no sim, so a `throughput` milestone line can never be marked from a test. It runs every 10 s from the gate update (:111, #1271 L6b-2).

**So** do not unit-test the throughput mark without a sim. Test milestone marking on the sim-free paths instead: `ResearchGate_MarkBuild` (researchgate.cpp:356-363) and its test TEST(ResearchGate, SwitchedTierOutsideTheOldBoundsMarksItsBuildLine) (:797).

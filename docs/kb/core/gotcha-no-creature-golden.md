---
id: core.gotcha-no-creature-golden
title: No creature golden hash, so a creature scheduling change cannot break determinism/state-hash
kind: gotcha
area: core
topics: [determinism, goldens, creatures, perf]
sources: [tests/scenarios/golden_hashes.txt, src/space/animals.cpp, tools/ci/perf_budgets.txt, tests/scenarios/perf_creatures60.cpp, "#3689", "#1650"]
paths: [src/space/animals.cpp, tools/ci/perf_budgets.txt, tests/scenarios/golden_hashes.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2514bd7c kb-core-gotchas-redo
status: draft
---
The determinism goldens (tests/scenarios/golden_hashes.txt:5-7, scenario determinism/state-hash) cover cranked edits, the factory and flowing water; no golden covers creature AI (checked staging 2514bd7c). So a change to how often a creature's mind decides cannot trip a golden hash. It can still change play: a mind that decides less often reacts later, so hits and damage can differ at high creature counts.

The #3689 mind scheduler is the live example: the #1650 slice-2 distance tiers (15 / 60 / 96 m) are gone (src/space/animals.cpp:253-254); over budget a mind decides later (this frame's plan at :1902-1912, round-robin cursor gMindCursor at :257, per-mind cost gMindMeanMs at :258).

Safe pattern for a scheduling change: keep every mind deciding every frame at low counts (a budget that only cuts when the count or the measured cost demands it), and keep the per-decision sim time (brainDt, animals.cpp:2024) equal to the creature's step for minds that do run, so a low-count frame stays bit-identical.

Perf watch: scenario perf/creatures-60 (tests/scenarios/perf_creatures60.cpp:23), limits in tools/ci/perf_budgets.txt:17-19 (frame mean 3.7 ms, frame p95 4.4 ms, animal update mean 0.021 ms).

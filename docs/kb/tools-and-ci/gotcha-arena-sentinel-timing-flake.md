---
id: tools-and-ci.gotcha-arena-sentinel-timing-flake
title: "creatures/arena-sentinel: the dart check is state-based since #4303 - a FAIL means fewer than two throws by the 12 s deadline"
kind: gotcha
area: tools-and-ci
topics: [scenarios, ci, flake, sentinel]
sources: [tests/scenarios/creatures_sentinel.cpp, resources/data/ranged_weapons.txt, src/space/creatures.cpp, src/space/scenario.cpp, "#4303", "proposal #1603"]
paths: [tests/scenarios/creatures_sentinel.cpp, resources/data/ranged_weapons.txt, src/space/creatures.cpp, src/space/scenario.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1603
status: draft
---

The step 'it charges and shoots, and stays put' in tests/scenarios/creatures_sentinel.cpp (12.0 s deadline) is state-based since #4303, not a fixed 9 s window: it returns false until Animals_ProjectilesThrown() - S.thrown0 >= 2 (two throws: the sentinel winds up, fires, reloads at its 2.5 s rate and fires again), and src/space/scenario.cpp fails the step when c.clock passes st.deadline. The check is named 'darts shot (two throws by the deadline)'. ruin_sentinel shoots through the sentinel_dart row of resources/data/ranged_weapons.txt (windup=1.2, rate=2.5), pinned by RangedKeyTakesItsNumbersFromTheLauncherRow in src/space/creatures.cpp. Triage: a dart-count FAIL now means fewer than two throws within 12 s of step start (late first wind-up beyond ~7 s, blocked line of sight, or an interrupted wind-up), not a thin 9 s margin; a lone 'darts shot in 9 s' FAIL predates the change. Check scenario_history before blaming a PR.

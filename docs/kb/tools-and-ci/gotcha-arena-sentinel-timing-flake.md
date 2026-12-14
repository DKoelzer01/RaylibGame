---
id: tools-and-ci.gotcha-arena-sentinel-timing-flake
title: "creatures/arena-sentinel: a lone 'darts shot in 9 s' FAIL is a timing-margin flake, not a PR regression"
kind: gotcha
area: tools-and-ci
topics: [scenarios, ci, flake, sentinel]
sources: [tests/scenarios/creatures_sentinel.cpp, resources/data/ranged_weapons.txt, src/space/creatures.cpp, src/space/scenario.h]
paths: [tests/scenarios/creatures_sentinel.cpp, resources/data/ranged_weapons.txt, src/space/creatures.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 a99f38b3 kb-sentinel-flake-card-redo2-3893
status: draft
---

A lone FAIL of 'darts shot in 9 s' in creatures/arena-sentinel, while 'charge-ups (telegraphs)' and 'darts that hit' pass, is a timing-margin flake, not a PR regression. The step in tests/scenarios/creatures_sentinel.cpp returns false until c.t >= 9.0 (sim seconds since the current step began; c.t is in src/space/scenario.h), then requires Animals_ProjectilesThrown() - S.thrown0 > 1.5: more than 1.5 darts, so at least two throws, inside the 9.0 s window. The ruin_sentinel shoots through the sentinel_dart row of resources/data/ranged_weapons.txt, pinned into the creature spec by RangedKeyTakesItsNumbersFromTheLauncherRow in src/space/creatures.cpp; that row has a windup and a rate. A late first throw (slow aggro, blocked line of sight, an interrupted wind-up) leaves one dart and fails this check alone. Before blaming a PR, check scenario_history for the scenario; see tools/ci/nightly_scenarios.txt for current quarantine state.

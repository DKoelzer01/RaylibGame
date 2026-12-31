---
id: water.test-map-ipbf-unit-tests
title: "IPBF unit tests: gates, skipped studies, their env switches"
kind: test-map
area: water
topics: [ipbf, tests]
sources: [src/engine/ipbf_solver_test.cpp:IpbfStudyOn]
paths: [src/engine/ipbf_solver_test.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-water-3893
status: draft
---
The IPBF unit tests are in `src/engine/ipbf_solver_test.cpp`.

- Report-only studies skip unless `RAYLIBGAME_IPBF_STUDY` is set (not starting with "0"), including the `IpbfSceneE` dynamics studies, so the particle-ledger check in `SceneEDyn` does not run by default.
- `RAYLIBGAME_IPBF_TIMING_ROUNDS` (1-20, default 1) sets timing rounds.
- `RAYLIBGAME_IPBF_DROP_SECONDS` (1-60, default 5) sets the length of `IpbfBench.SleepDrop32k`.
- Pinned-hash and resting-box tests are gates in the default run.
- `LegacyConfig()` is the pre-#4210 A/B baseline.

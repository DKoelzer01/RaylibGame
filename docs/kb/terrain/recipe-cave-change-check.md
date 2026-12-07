---
id: terrain.recipe-cave-change-check
title: How to check a cave or density change
kind: recipe
area: terrain
topics: [caves, density, testing, gpu, recipe]
sources: [src/space/main.cpp, tests/scenarios/caves_block_cost.cpp, tests/scenarios/caves_islands.cpp, "#2070", "#2199", "#2025", C:/Users/dewey/RaylibGame-terrain/build/session-handoff.md]
paths: [src/space/main.cpp, src/engine/voxel.cpp, src/engine/cavekinds.h, resources/compute/terrain.glsl]
confidence: session-claim
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
The order the Terrain session used for every cave step of #2070, #1076 and #2431 (the steps are from its handoff;
the hash line and the flags were looked up on staging). Steps 1-3 run headless in the sandbox
(`tools/sandbox.sh`), so they need no slot.

1. **Existing caves did not move.** Give the change an A/B switch, then compare
   `$GAME --seed 42 --bench 1 --cave-stats 60 600` with the switch off against staging: the line
   `bench: cave stats: density hash <16 hex>` must be equal. A change meant to add caves only passes when "off"
   equals staging; a pure cost change (a cull, a cache) passes when on equals off. R 60 D 600 is quick; larger R
   takes minutes (`terrain.gotcha-slow-terrain-tools`).
2. **CPU and GPU agree.** `$GAME --seed 42 --bench 1 --test-terrain-gpu`: every part PASS, and the printed count
   of differing samples is 0 (`terrain.test-map-gpu-check`). No "bench: terrain gpu" lines at all is a failed run,
   not a pass.
3. **Unit tests.** `$TESTS --gtest_brief=1`; compare the number of tests run with the number passed. A new kind
   updates `CaveKinds.TodaysKindsAndTheirIndex`.
4. **Cost.** `caves/block-cost` and `caves/chunk-build` before and after, on a -O3 build in a quiet slot. Their ms
   values are metrics, not gates: compare them yourself. A cave segment is 24 floats in the GPU record; a count
   that divides by another size is wrong (#2199).
5. **Floating rock.** `caves/islands` on the runner (200-530 s; `runner-evidence` on the PR). It judges per room,
   so say how many rooms were in the sample (#2025).
6. **Look.** The feature's view scenario, or a capture at a place where it occurs; look at the contact sheet
   (`terrain.gotcha-bench-camera-in-terrain`).

In the PR: the two hashes, the GPU count, the cost table, the capture path, and every GUESS value on #2479.

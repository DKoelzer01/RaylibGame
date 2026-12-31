---
id: space.test-map-ring-bench
title: "The ring gate: what --test-ring checks"
kind: test-map
area: space
topics: [benches, ring, promotion, saves, regression]
sources: [src/space/ring_test.cpp:RingTest_Update, src/engine/ring.cpp, tools/regression.sh, "#1560"]
paths: [src/space/ring_test.cpp, src/engine/ring.cpp, src/engine/ring.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 fact-check
status: reviewed
---
`--seed 42 --bench 3 --test-ring` (an `L` line of the opt-in `space` set in `tools/regression.sh`). `RingTest_Update`
in `src/space/ring_test.cpp` is the main automated guard of `RingSystem`; `--test-smallbody` (`L`, src/space/main.cpp) also
lands on a promoted ring rock. No unit test or scenario refers to `RingSystem`. The ring gate prints `bench: ring gate: PASS/FAIL`.

What it checks, in order:
- the system has a ring with at least 50,000 rocks;
- flying to the largest rock under 90 m mean radius, from 900 m: the frame time averages under 8 ms and the rock is
  promoted;
- the promoted body's pose equals the analytic one (`Frames_RingRockPose`): centre and velocity within 1e-6,
  a surface point within 1e-3 m, spin within 1e-9;
- a hole is dug; a second interest centre keeps the rock promoted while the camera is 20 km away; without it the
  rock is demoted, and `Frames_PoseOf` still resolves its netId;
- on return the hole is still there; after save and load it is still there;
- standing on the asteroid `bastion`: grounded over 90% of the time, gravity felt between 0.5 and 3.0 m/s^2, no
  deaths;
- the terrain arena stays under its capacity bound (#1560, crash: terrain arena grows to 146 M vertices flying to a
  large ring asteroid).

Run it after any change to promotion, demotion, the dormant store, rock generation or ring saves
(`space.ring-system`, `space.invariant-ring-rock-index`). It takes screenshots; they are not compared.

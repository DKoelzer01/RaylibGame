---
id: water.gotcha-lockstep-parity-flake
title: fluid/displaced parity flakes on staging; do not read one pass as proof
kind: gotcha
area: water
topics: [parity, scenarios]
sources: ["#3427", "#3417", "#3418", "PR #3422", "src/engine/fluid.h:DrawnCurrentAt"]
paths: [src/engine/fluid.cpp, src/engine/voxel.cpp]
confidence: doc-derived
supersedes: []
verified: "2026-12-10 92d03199 kb-review (unverified: flake status after #3440)"
status: draft
---

**Obsolete (user ruling 2026-12-12 "Water: CPU only"; GPU sim deleted, #4907):** the `--scenario-parity` tool and the
GPU run it compared against no longer exist, so this card's symptom and its fix are history. Kept so old issue
references still resolve; do not run parity work (`water.cpu-only-fluid-sim`). Historical text below.

Symptom: `--scenario-parity fluid/displaced 700` passed 4 of 6 runs on plain staging (CPU and GPU parted at tick 1, 4
or 13; #3427). Part of the cause was the lockstep tick grid starting on a wall-clock dependent frame; #3440 anchors it
per scenario step (water.switch-fluid-lockstep) and the check then passed 10 of 10. If it flakes again, one pass proves
nothing: run several. `fluid/flow 400` and `fluid/u-bend 400` were stable.
Related trap: the parity tool prints FAIL when the scenario ends before the requested tick count: ask for fewer ticks.
Do not read a GPU-vs-CPU difference in scenario captures as a kernel difference before running the parity tool. Since PR
#3422 (#3417) lockstep GPU draws the solver's own current (synchronous flow-pack download), not a slope-estimated one;
`Fluid::DrawnCurrentAt(body, local)` (m/s, -1 = none) is the test hook.

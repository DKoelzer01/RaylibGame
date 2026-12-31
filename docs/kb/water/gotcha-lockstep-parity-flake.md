---
id: water.gotcha-lockstep-parity-flake
title: "Obsolete: the CPU/GPU parity flake (the parity tool and the GPU sim are deleted)"
kind: gotcha
area: water
topics: [parity, scenarios]
sources: ["#3427", "#3417", "src/engine/fluid.cpp:Fluid::DrawnCurrentAt", "decisions.md 2026-12-12 Water: CPU only"]
paths: [src/engine/fluid.cpp, src/engine/fluid.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-water2
status: draft
---
**Obsolete (user ruling 2026-12-12 "Water: CPU only"; GPU sim deleted, #4907):** `--scenario-parity` and the GPU run it
compared against no longer exist. Do not run parity work (`water.cpu-only-fluid-sim`). Kept so old references resolve.

Was: #3427, `fluid/displaced` parted between CPU and GPU in some runs. The lockstep tick grid has since been anchored per
scenario step (`water.switch-fluid-lockstep`).

Test hook that remains (#3417): `Fluid::DrawnCurrentAt(body, local)` returns the solver's current over the column holding
the point, in m/s; -1 when the brick has none published.

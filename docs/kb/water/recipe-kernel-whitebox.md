---
id: water.recipe-kernel-whitebox
title: "Whitebox-testing the CPU kernel: switch globals re-read in both runners; Pass aggregate-constructs"
kind: recipe
area: water
topics: [fluids, tests, switches, cpu-tick]
sources: [src/engine/fluidkernel.cpp:Substep, src/engine/fluidkernel.cpp:TickFused, src/engine/fluidkernel.cpp:Pass, "#747"]
paths: [src/engine/fluidkernel.cpp, src/engine/fluidkernel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-3893-g2
status: draft
---
Whitebox-testing the CPU kernel from the GoogleTest blocks in `src/engine/fluidkernel.cpp` (rig:
`water.test-map-fluid-kernel-unit-tests`).
- `gApplyFast`, `gFlagFixup`, `gFallVec`, `gFlowSplit` (fluidkernel.cpp) are re-read from the environment at the top of every
  `Substep` AND per group in `TickFused` (a group covers up to 4 substeps): flip one with `setenv`/`_putenv_s`
  between runs on either runner; wire a NEW switch global into BOTH read sites or one runner ignores it. (Not the
  read-once static style - `water.gotcha-env-flag-styles`; unset what a test sets.)
- `Pass` (anonymous namespace in `namespace FluidKernel`) aggregate-constructs: `const Pass ps{ g, p, 0,
  g.a.data(), g.b.data() };` calls `headNow`/`headPrev`/the pass helpers directly (RunPass: pass 0 reads `g.a`,
  writes `g.b`).
- First-substep trap (pressure pass): on a fresh grid every `pr` entry is 0. `headPrev` reads that 0 for a processed
  cell and falls back to the cell's own surface only for an unprocessed one. For a full cell the difference comes from
  the same-kind neighbour ABOVE: a full unprocessed one gives 255 + 255, a processed one 0 + 255. Side (capped cells
  only) and below neighbours stay under the starting 255. Pin expectations against the `pr` and `processed` state the
  test creates.

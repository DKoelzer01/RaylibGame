---
id: water.test-map-fluid-kernel-unit-tests
title: Fluid kernel unit tests: where they live, flipping kernel switches, the downFlux exhaustive recipe (#747)
kind: test-map
area: water
topics: [fluids, tests, switches, cpu-tick]
sources: [src/engine/fluidkernel.cpp:Pass::downFlux, src/engine/fluidkernel.cpp:Pass::downFluxVec, src/engine/fluidkernel.cpp:Substep, "#747"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 apply/fall-vec-downflux-branchfree-747 fallvec-review
status: draft
---
How to write a unit test against the CPU fluid kernel's internals.
- The kernel tests are GoogleTest blocks inside `src/engine/fluidkernel.cpp`, under `#ifdef RAYLIBGAME_UNIT_TESTS` (after the `FluidKernel` namespace closes). `Pass` sits in an anonymous namespace inside `namespace FluidKernel`, so a test in the same translation unit names it `FluidKernel::Pass::downFlux(...)`; its static helpers (`downFlux`, `downFluxVec`) need no Grid.
- Kernel env switches are re-read on every `Substep` (the `gApplyFast` and `gFallVec` globals are set there from the environment), so a test may flip one with `_putenv_s` / `setenv` between runs and gets the new path on the next tick; `EnvFlag` treats unset, empty, "0", "false" and "off" as off. A test that sets one must unset it at the end.
- Exhaustive recipe for a branch-free twin of a pure integer function (`FluidKernel.FallVecDownFluxExhaustive`): a full 256x256x256 sweep over (upper fill, lower fill, lower shut byte in bits 24-31) with both cells flagless, then a boundary sweep over fill in {0,1,254,255}, upper flags 0..3, lower flags 0..15 (SOLID, SOURCE, DUG, SINK), the lProc and lExists bits, shut in {0,255} and same-kind versus different-kind. `ASSERT_EQ` the twin against the reference with the inputs in the message.
- Cell word layout used by the test: fill bits 0-7, flags bits 8-15 (SOLID 1, SOURCE 2, DUG 8, SINK 16), kind in the flags field from bit 13, shut bits 24-31.

---
id: water.test-map-fluid-kernel-unit-tests
title: "Fluid kernel unit tests: where they live, flipping kernel switches, the downFlux exhaustive recipe (#747)"
kind: test-map
area: water
topics: [fluids, tests, switches, cpu-tick]
sources: [src/engine/fluidkernel.cpp:Pass::downFlux, src/engine/fluidkernel.cpp:Pass::downFluxVec, src/engine/fluidkernel.cpp:Substep, "#747"]
paths: [src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck
status: draft
---
How to write a unit test against the CPU fluid kernel's internals.
- The kernel tests are GoogleTest blocks inside `src/engine/fluidkernel.cpp`, under `#ifdef RAYLIBGAME_UNIT_TESTS` (after the `FluidKernel` namespace closes). `Pass` sits in an anonymous namespace inside `namespace FluidKernel`, so a test in the same translation unit names it `FluidKernel::Pass::downFlux(...)`; its static helpers (`downFlux`, `downFluxVec`) need no Grid.
- Some kernel env switches are re-read, by `Substep` on every call and by `TickFused` per group (up to 4 substeps): `RAYLIBGAME_FLUID_APPLY_FAST`, `_FLAG_FIXUP`, `_FALL_VEC`, `_FLOW_SPLIT`. A test may flip one of these with `_putenv_s` / `setenv` between runs. `RAYLIBGAME_FLUID_GROUPS`, `FLUID_COL_QUARTER` and `FLUID_ADVECT_Q` are `static`, read once. The `Params` member defaults (`RAYLIBGAME_FLUID_SHARE_INT`, `FLUID_COLUMNS`, `FLUID_NOADVECT`, `RAYLIBGAME_FLUID_PRESSURE`, `FLUID_CARRY`, `FLUID_DAMP`) are read again each time a `Params` is constructed. `_FALL_VEC` and `_FLOW_SPLIT` use `EnvFlag` (unset, empty, "0", "false", "off" are off); `_APPLY_FAST` and `_FLAG_FIXUP` parse with `atoi`, and `_APPLY_FAST` is on when unset. A test that sets one must restore it at the end.
- `FluidKernel.TickFusedWithFallVecIsBitIdentical` (#747): the fused runner `src/engine/fluidkernel.cpp:TickFused` with RAYLIBGAME_FLUID_FALL_VEC on is bit-identical to BeginTick + n x `Substep` with vec on, and vec on equals vec off; DamBreak(2, true) rig, cases {3,false}, {6,false}, {3,true}. The switch is set with setenv/_putenv_s because `Substep` and `TickFused` re-read it per substep/group: assigning the `gFallVec` global directly is overwritten before the first tick.
- Exhaustive recipe for a branch-free twin of a pure integer function (`FluidKernel.FallVecDownFluxExhaustive`): a full 256x256x256 sweep over (upper fill, lower fill, lower shut byte in bits 24-31) with both cells flagless, then a boundary sweep over fill in {0,1,254,255}, upper flags 0..3, lower flags 0..15 (SOLID, SOURCE, STATIC, DUG; not SINK, which is 16), the lProc and lExists bits, shut in {0,255} and same-kind versus different-kind. `ASSERT_EQ` the twin against the reference with the inputs in the message.
- Cell word layout used by the test: fill bits 0-7, flags bits 8-15 (SOLID 1, SOURCE 2, DUG 8, SINK 16), kind in word bits 13-15 (flags bits 5-7), shut bits 24-31.

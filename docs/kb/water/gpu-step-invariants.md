---
id: water.gpu-step-invariants
title: The GPU fluid step: buffers, pass order and the rules a kernel change must keep
kind: subsystem
area: water
topics: [fluids, gpu, parity, shaders]
sources: [resources/compute/fluid_step.comp, resources/compute/fluid_delta.comp, src/engine/fluid.cpp:GpuTick, src/engine/fluid.cpp:GpuInit, src/engine/fluid.cpp:GpuReadback, src/engine/fluidkernel.h:FluidKernel::Grid, src/engine/fluidkernel.cpp:FluidKernel::Substep, "#642", "#680", "#840", "#1168", "#1942", "#2116"]
paths: [resources/compute/fluid_step.comp, resources/compute/fluid_delta.comp, resources/compute/half_rn.glsl, src/engine/fluid.cpp, src/engine/fluidkernel.cpp, src/engine/fluidkernel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
**Shaders** (`GpuInit`): `fluid_step.comp` (the kernel) and `fluid_delta.comp` (CPU changes) are required;
`fluid_pack.comp`, `fluid_flowpack.comp` (readback) and `fluid_groups.comp` (dry-cell skip, `RAYLIBGAME_FLUID_GROUPS=0`
off) are optional. All in `resources/compute/`.

**Cell word** (both kernels): uint32 = fill | flags << 8 | target << 16 | ground share << 24, at `slot * 4096 + x +
16 y + 256 z`. Flags: `water.sites-bricks-cells`.

**`fluid_step.comp` bindings** (`local_size_x = 64`): 0 CellsIn, 1 CellsOut, 2 Nbr (slot * 6 + face, -1 none), 3 List,
4 InS, 5 Flags (bit 0 changed, bits 1-6 face requests), 6 Watch, 7 Flux, 8 FacesP, 9 FacesN, 10 Mask, 11 Groups,
12 SinkOut, 13 ColScratch, 14 Press, 15 PressN. `fluid_delta.comp` shares 0 (cells), 2 (flags), 3 (Nbr), 10 (mask).

**One substep** = dispatches with the uniform `pass`: 0 vertical (A -> B), 1 face flows and column plans, 3 column move
(only with column flow), 2 apply (and evaporation, one substep in 2400). The CPU twin `FluidKernel::Substep` runs the
same order. The headers still say "three passes".

**`GpuTick` order:** readback of the last tick -> slots (awake bricks plus two rings of neighbours; a slot is given
back after 80 ticks asleep) -> deltas (mode 0, then mode 1 overflow up the column) -> zero the faces of sleeping
bricks -> the list (awake bricks and neighbours that run beside them) -> n substeps -> pack and readback (async in
play, synchronous in lockstep).

**Rules a kernel change must keep:**
- Only **processed** bricks exchange water; a brick in the read-only ring is read, never written.
- A pass writes only its own slot's cells, faces and flags; anything shared between threads uses integer atomics (the column limiter's `dem`,
  `cap`, pair codes), so the result does not depend on thread order.
- The CPU twin's fan-out is parallel-safe: ownership plus barriers. `RunPass` strides slots across parts (`parts = max(1, min(n, CpuThreads()))`; one part owns each slot per fan-out, so its cells run single-threaded); cross-slot reads are data an earlier pass wrote, fenced by `ParallelParts` returning only when every part is done; cross-slot writes inside a pass are only commutative integer atomics (delta moves into `g.delta`, `dem` / `cap` counters, flux, face-wake flags). A refan-out or pass fusion (one fan-out per tick, #747) must keep the phase order, one-part-per-slot ownership, and cross-slot effects commutative or read-only - breaking any breaks the factory sim's determinism.
- Every float the CPU must reproduce: divide with `divRN`, keep products in `precise` variables, store halfs with
  `packHalfRN` (never `packHalf2x16` alone, #2116).
- Floats that depend on the site (gravity root, friction, `dt`, `units`, `hu`, `wakeUnits`) are computed on the host
  and passed as uniforms or in `InS`; do not recompute them in GLSL.
- `InS` holds the float bits of the slot's gravity root and is never 0: 0 means "slot not run".
- An empty cell that receives fluid takes the giver's kind (`water.kinds-never-mix`).
- A cell never exceeds 255 minus its ground share; unit tests `FluidKernel.CellsNeverOverfill`,
  `FluidKernel.DamBreakConservesWaterExactly`, `FluidKernel.IsDeterministic`.
- A new per-cell buffer needs (inferred from the existing ones): a binding here, a field in `FluidKernel::Grid`, upload and carry between ticks in
  `GpuTick` / `CpuTick`, and a reset when a slot is reused.

Bricks with an upload pending keep their CPU state at readback (`GpuReadback`); face requests wake or create the
neighbour in a fixed order (`FlushEnsures`).

Not read for this card: the bodies of `fluid_pack.comp`, `fluid_flowpack.comp`, `fluid_groups.comp`; the pressure
pass's rules.

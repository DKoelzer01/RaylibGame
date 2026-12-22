---
id: water.contract-brick-kernel-state
title: "Brick state contract for the persistent CPU slots: Brick* keys, faces/carry/press readers, zeroFaces, gmask"
kind: contract
area: water
topics: [fluids, cpu-tick, cpu-slots, bricks]
sources: [src/engine/fluid.cpp:Site::ensure, src/engine/fluid.cpp:Fluid::Reset, src/engine/fluid.cpp:Fluid::HeadAt, src/engine/fluid.cpp:CpuTickPersistent, src/engine/fluid.cpp:Fluid::Restore, src/engine/fluidkernel.cpp:FluidKernel::BeginTick, src/engine/fluidkernel.cpp:Pass::cell, "#3651"]
paths: [src/engine/fluid.cpp, src/engine/fluidkernel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kb-factcheck-w2
status: draft
---
Rules a persistent-slot CPU path (`RAYLIBGAME_CPU_SLOTS`, #3651) relies on:

- **Stable key:** a `Brick*` stays valid across ticks. Bricks are `unique_ptr`s, made in play by `Site::ensure` (also by `Fluid::Restore` and bench scenes) and never erased individually; they die with their sites, in `Fluid::Reset` and in `Fluid::Restore` (it drops the body's sites). A slot table keyed by `Brick*` must be cleared (`CpuSlotTableClear`) wherever sites die.
- **Readers of the kernel vectors:** `faces` is read by the next pack and by publish's flow copy (only when `colFlow` is empty). `faces`, `carry` and `press` are also read by the state hash and `Fluid::Capture`; the persistent path does not write `carry` back to the brick, and writes `press` only at slot release. `press` is read by `Fluid::HeadAt`; with `gCpuSlots` and pressure on, `HeadAt` reads the grid `pr` row instead of `b->press` while a slot is held. `fill`/`flags` must be unpacked whenever the slot's changed bit is set: publish snapshots, query helpers, drying and every host writer read `b->fill`.
- **Packed grid is kernel-internal:** the kernel's packed uint32 cell grid (`Grid::a`, `Grid::b`) exists only inside fluidkernel: the host `Brick` is already struct-of-arrays (`fill`, `flags`, `target`, `shut` byte arrays), and save reads host bytes. Splitting `fill`/`flags` into separate words would touch only fluidkernel, the `CpuTick` pack/unpack glue and the gmask relay - no host layout changes.
- **Clears:** every transition to `active = false` clears faces and carry; publish settle and the persistent tick's sleep paths set `zeroFaces = true`, so a re-acquired slot packs zeros exactly like a fresh pack. No download is needed at release for faces/carry.
- **gmask relay:** `BeginTick` hard-codes `gcur = 0`; wet-group history words 0,1 are the last substep, 4,5 the one before (words 2,3 are rewritten before any read). The CPU pack relays `cpuMask[0..3]` into words {0,1,0,0,2,3} and unpack reverses via `gcur` and `(gcur+2)%3`. A refactor of the pack/unpack glue must reproduce this relay for bit-identity.

- **Cell flag words:** kernel flag constants (fluidkernel.cpp anonymous namespace) `SOLID = 1`, `SOURCE = 2`, `DUG = 8`, `SINK = 16` mirror `WaterField::kSolid/kSource/kDug/kSink` (waterfield.h). A pure `SOURCE` cell is held at its target every step (`Pass::cell` sets `nf = TG(c)`) and never takes water (the flow helpers return 0 for `SOURCE`); it gives only into `DUG` (`downFlux`, `colPair` checks); `SOURCE|SINK` takes its net intake into `g.sinkOut` (`Pass::cell`). Kind bits are `kKindMask` (0xE0, waterfield.h), inside the flag byte. The host unpack copies only the kernel word's kind bits into `b->flags` (`(flags & ~kKindMask) | kind`), keeping the host's other flag bits, so manually set flag bits on a brick survive `CpuTick` - hand-built bench sites write flags directly (no `Classify`) and rely on this.
- **Word identity:** `Pack(f, fl, c) == c` exactly when `f == F(c)` and `fl == FL(c)` (`Pack` keeps `c`'s top 16 bits, `TG` and `SH`). So a pass-2 store that writes back the same fill and flags is a no-op, and with `H(0.0f) == 0.0f` and `H(Vec4{}) == Vec4{}` quiet-cell early-outs are provable (#747).

**Not:** do not hold a `Brick*` past `Fluid::Reset`, and do not skip the `fill`/`flags` unpack.

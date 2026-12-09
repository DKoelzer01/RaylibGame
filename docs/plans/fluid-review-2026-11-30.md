# Fluid sim and water rendering review (2026-11-30, read-only: nothing was run)

Tree read: this worktree (face flow still the default; PR #2292 (column-pair water flow on by default) is open, labelled ready).

## 1. Verdict

There is no single core physics bug. There are two families that feed each other.
**The "hexagonal pointy grid" is a rendering problem, not a sim problem**: the water density handed to marching cubes is a
thin slab with on/off rules (film lift, sheet rule, skin cull) switched per brick by a `moving` flag, sampled on a chunk
lattice that is tilted against the fluid cells (body axes vs the site's local frame; an oblique cut of a cubic lattice is
a hexagonal pattern). **The speed problems are sim discretisation and clock problems**: flow is quantised to whole fill
units per substep, the two lateral models (face, column) have different non-physical terms, and the sim clock falls behind
the wall clock under load. The link between the families: the sim's 1-unit trickles and stuck films are exactly the input
the renderer's thresholds turn into 5 cm spikes. All rules are written in fill units, rows and bricks, and several
constants were never rescaled from 1 m to 0.25 m cells (`kShallow` 64 units, sheet tolerance 8, redraw 6: waterfield.cpp:17, 190; fluid.cpp:1343).

## 2. Root causes, ranked

### Hex grid / pointy thin water

**H1. The water density is a slab one solid row thick under the bed (confidence 0.6 that this is the "hexagonal" look).**
- Code: `surface()` keeps a solid cell "in water" only if the cell directly above is wet (waterfield.cpp:240-246);
  `openSurface` returns none for any solid cell (168); a dry column is a constant `ISO - G*0.5*cs` whatever the sample
  height (303-308). So under water of depth d the field is wet for d + 0.25 m, then dry.
- Why it shows: a lattice edge crossing the surface needs its lower end inside the slab. Level-0 chunks (stride 0.25 m,
  voxel.h:28) just manage (slab 1.2 cells vs up to 1.73 cells of cube diagonal when "up" is near the lattice's 111
  direction: marginal). Level 1+ (stride 0.5 m and up, used beyond about lodFactor x 16 m, world.cpp:880) do not: only
  isolated lattice points fall in the slab, each makes a pointed cap, and the caps sit on an oblique lattice plane =
  hexagons with gaps. Thin water only; disappears once the water is deeper than about one stride.
- History: #679 (shallow water reads as a honeycomb from a distance) found "not the sim", "vanishes once deeper", "0.25 m
  cells show it more", three shading/skin fixes "no visible change"; its last comment leaves "diamonds while it spreads"
  to Water and it was closed on the terrain fix. Same signature as the B-spline test (no change: the blend is not it).
- Confirm: a `TEST(WaterField, ...)` beside the existing ones: flat 0.3 m pond over solid rows, sample `density()` down a
  vertical line; it must stay >= ISO for one stride (0.5, 1 m) below the surface. Today it drops at bed - 0.25 m.
  In game: `WaterTriangleProbe` over a 0.3 m deep sandbox basin from 60 m: drawn area / basin area (expect ~1, predict
  well under). Refuted if the user's grid is also there within ~10 m on water deeper than 0.3 m.

**H2. The moving-film lift turns every wet cell under 52 units into a 5 cm column, also on top of water (confidence 0.9
the behaviour exists, 0.55 that it is the "freshly awoken over still water" grid).**
- Code: waterfield.cpp:172-177 returns `ck + (sh + max(f, kFilmLift))/255` for any `f < 64` in a `moving` brick, before
  the `topsFluid` test (183) that only the resting path uses. A top cell holding 1 unit over a full cell is drawn 5.1 cm
  high; its neighbour holding 0 is drawn at 0 (201-203). A thin wave or a 1-unit trickle over a still pool is therefore
  a field of 5 cm pyramids at the 0.25 m pitch. On ground the same happens to 1-2 unit specks.
- The row above disagrees: an empty cell over a film returns the unlifted surface (203), so the implied surface jumps
  4.8 cm across the row boundary, and where `sh + 52 > 255` (about 20% of cells on a slope) the lift is partly lost,
  by an amount that depends on the lattice phase (a moire against the tilted lattice).
- Why "freshly awoken": `moving` is per brick (fluid.cpp:1296-1298, 5 s hold), and the flip forces a redraw of exactly
  the cells with 0 < fill < 64 (1343-1345). After that, changes under 6 units do not redraw, so the spikes stand.
- Confirm: unit test: moving brick, column A = full cell + 2 units above, column B = full cell + 0; `surface()` must
  differ by 2/255 cell, today 52/255. New scenario "water/film-over-pool": pit filled to a row boundary, asleep, 20 L
  poured at one end; probe the mesh's radial height range at the far end (expect < 1.5 cm, predict ~5 cm).
  Refuted if the grid is unchanged with the lift limited to cells whose cell below is solid.

**H3. The skin cull drops whole triangles by their centre, with a per-brick 15 cm / 2 cm switch (confidence 0.4).**
- Code: voxel.cpp:4066-4079, constants 3722-3723. Resting simulated water under 15 cm over the ground is not drawn at
  all; on wake everything from 2 cm up appears at once. A 5 cm lifted film over real terrain (the cell's ground share is
  not the terrain mesh) sits within the 2 cm margin triangle by triangle, so what is left is the marching-cubes
  triangulation itself. The shore cut next to it (3937-3974) is already per vertex and continuous; this one is not.
- Confirm: count triangles removed by this test in a probe box over a thin sheet, and capture with `kSkinMoving` 0.

**H4. The drawn current still shows the triangles (mechanism confirmed in #2493 (pit water renders as shards): current
zeroed = clean; residual confidence 0.3 for the grid).** PR #2681 (drawn current from its neighbourhood's mean) fixed
direction disagreement. Left: `vspeed` jumps 0 -> 0.38 m/s at speed 0.01 (water.fs:131; the attribute's first step is
0.0157 m/s, voxel.cpp:4254), so the ripple pattern tears along a per-triangle line; a brick with no published flow gets
a Manning current from its surface slope (voxel.cpp:4150-4157), so a film at rest on a slope "runs" until the brick
wakes and the solver's zero replaces it; any vertex tilted past 14 degrees in a moving brick gets up to 3 m/s and foam
(4193-4203), which is every film edge. Confirm: `fluidDebug` view of the same frame (speed mosaic = this cause).

### Speed

**S1. Column mode has no sub-unit carry: thin or slow flow is frozen or far too fast (confidence 0.8; default once PR
#2292 merges).** fluidkernel.cpp:533-534 `if (plan < 1) return q`, 555-556 `floor`, 562; same in fluid_step.comp:573,
586-589. One unit a substep is 7.35 L/s per face = `u*h >= 0.029 m^2/s`: a 2 cm sheet moves at 1.47 m/s or not at all.
With the kernel's own friction a uniform sheet on a 5% slope saturates at 0.89 unit a substep and never moves; the
limit is about 2 cm at 5%, 3.5 cm at 1%. The same quantum gives stick-slip (a pair moves one unit, overshoots, moves
it back), the "pond jitters a unit every tick" that the `kMatchPlan` rule patches, and bricks that never sleep:
any nonzero Q keeps the brick flagged (623). Fits #2631 (fluid/flow 'the water went to sleep' fails on the runner).
- Confirm: fluid/slope-drain with `FLUID_COLUMNS=1` vs `0`, its 10-39 unit bucket at 20 s and 240 s (prediction: columns
  leave many, faces none). Kernel unit test: 2 cm sheet on a 5% slope, volume past a line after 5 s (expect > 0).

**S2. Face mode (today's default) spreads by a term that ignores dt (confidence 0.8 it is non-physical).**
`share = localDiff / visc` units per substep (fluidkernel.cpp:283-284, 294), and `SubstepScale()` is 4 at 0.25 m in face
mode, 1 in column mode (fluid.cpp:91-100, 1966-1967, 2145-2146). Thin water levels at a rate set by the substep count
(480/s), deep water through one surface layer. So speeds changed with the cell size and will change again with #2292:
falling water also goes from 120 m/s to 30 m/s (a whole cell a substep, fluidkernel.cpp:76-83, not scaled by g).

**S3. The sim clock is not the wall clock under load (confidence 0.7 that it is part of what the user sees).**
`Fluid::Update` skips while the job runs and catches up at most 8 ticks, dropping the rest (fluid.cpp:79-88, 2630-2640).
PR #2292's own note: about half real time at the dam with ~1650 awake bricks. The host levelling pass also runs 4x to
1x a second by awake-brick count (124, 1143). Tests run in lockstep on sim time, so they cannot see this.
- Confirm: log ticks run / ticks due in the dam bench and a pour bench; compare front speed in sim s and wall s.

**S4. Weir discharge about half (#2205 (dam bench fails on staging)): cause not found by reading (confidence 0.3 each).**
Candidates: the kernel (face mode drives the pool-to-crest face with the pool's column depth but moves water through
the top cell only); the bench's crest length from the height map, not the real overflow width. In column mode the
upstream-momentum lookup reads only the cell beside the run's bottom row (fluidkernel.cpp:503-509), so a bed that steps
down a row carries no momentum across the step. Confirm first with a 1D kernel unit test: rectangular weir in the
`DamBreak` fixture, steady inflow, head vs `q = 1.705 H^1.5`, both models. That separates kernel from bench.

**S5. #2040 (Luna pour leaves the spot faster than Terra): not explained.** I found no lateral term that speeds up at
low g. The numbers predate PR #2506 (the pressure pass's lag held Terra back more than Luna, per the #2037 comment in
fluidkernel.cpp:87-91), so Terra may have been the slow one. Re-measure before any work.

## 3. Fixes I would try first

1. H1: carry a wet column's surface down through the solid cells under it for at least the chunk's stride + 1 row (pass
   the stride to `ChunkSampler`). Rendering only: no GPU parity, no save. Risk: slivers on a cave roof under a pond
   (bound the walk; the in-terrain cull removes the rest); more `cellAt` calls per sample (memoised).
2. H2: lift only films whose cell rests on ground, never `topsFluid`; give the empty row above the same value; scale
   the lift with the fill (1 unit is not 5 cm) or skip fills of 1-2. Rendering only. Risk: #649 (thin moving films not
   drawn) comes back if the lift is cut too far: keep water/film-on-tiles and a trench capture as the guard.
3. H3: cut triangles against "terrain + skin" per vertex, as the shore cut does, and use one skin with hysteresis instead
   of the per-brick flip. Rendering only.
4. H4: make `vspeed` continuous at zero; no Manning current for a brick with no published flow. Shader and mesher only.
5. S1: a fractional-unit carry per column pair (CPU and GPU together; `faceP.z/w` are taken in column mode, so it needs a
   slot in the pair record), then retire `kMatchPlan`. Parity risk: medium (half-precision storage, both kernels).
   Saves: none (faces are not saved). Re-baselines: flow-meter, dam-break front, sleep times. Do this before or with
   #2292, or expect "water clings to slopes" reports at 2-3 cm instead of 1 cm.
6. S3: show sim-time ratio in the HUD/bench output, so a slow sim is reported as performance, not physics.
   S4: the 1D weir unit test before touching the dam bench again.

## 4. Not verified

- Nothing was built, run or captured; I looked at no screenshots. Every "why it shows" above is derived from the code.
- Whether the user's grid is near (level 0) or far (level 1+), on ground or on water: that decides H1 vs H2 vs H3.
  `lodSettings.lodFactor`'s live default was not read (2.0 is the struct default at world.cpp:917).
- The GPU kernel beyond the lines cited (fluid_step.comp:93, 573, 586-589); CPU/GPU parity was not checked. Whether a
  sleeping brick publishes an empty flow record in GPU mode (H4's Manning switch on wake).
- The B-spline experiment ran on the shore-dig pit only, so its "no change" says little about H2 on open thin water.
- The weir deficit's cause (S4) and the Luna pour (S5). PR #2292's diff beyond its three `FLUID_COLUMNS` lines.

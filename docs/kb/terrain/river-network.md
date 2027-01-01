---
id: terrain.river-network
title: The river network, terrain side
kind: subsystem
area: terrain
topics: [rivers, waterfalls, lakes, erosion]
sources: [src/engine/rivers.h:RiverNetwork, src/engine/voxel.cpp:PlanetField::rivers, src/engine/voxel.cpp:PlanetField::elevation, src/engine/erosion.h:PlanetErosion, "#547", "#641", "#2523", "#2524", "#631", "#2525", src/engine/rivers.cpp:RiverNetwork::forEachFallNear, src/engine/rivers.cpp:BackSlopeWalk, "#4042", "decisions.md 2026-12-25"]
paths: [src/engine/rivers.h, src/engine/rivers.cpp, src/engine/voxel.cpp, src/engine/erosion.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**Going forward (user, 2026-12-25):** rivers are to be solved inside the multi-pass bake, replacing the run-time channel and valley cut below (today's code). Build nothing new the old way: no landform added at run time.
Ruling: docs/notes/decisions.md "Terrain: every landform comes out of one bake, in several passes"; plan: `claude-media/notes/terrain/2026-12-25-bake-plan.md`.

`RiverNetwork` decides where rivers and lakes are and at what level; Terrain shapes the ground to fit. The water that
is drawn and simulated belongs to Water (`water.generated-water`, `water.river-release`).

**Bake-native** (the default, `bakeNative()`): the rivers are the bake's final drainage. Every 50 m flow cell draining
at least `Params::riverArea` is a node, linked to the cell it drains to. The level is the bake's filled surface (a
lake's level in a basin, else the worn channel). Levels never rise downstream and a tributary meets its river at that
river's level. (The header comment at the top of `rivers.h`, "~420 m cells", describes the older non-bake network.)

`PlanetField::rivers()` returns the network, built or loaded on first use (`std::call_once`); it returns nullptr on
moons, sandbox worlds and with `RAYLIBGAME_NO_RIVERS`. Storage: `terrain.bake-cache`.

**What the ground reads** (`PlanetField::elevation`):
- `forEachPieceNear(dir, reach, fn, rockSlope)`: the river pieces near a point, each with distance, level, half
  width, wet reach and its stored valley shape (`PlanetErosion::ValleyShape{rim, depth, floorShare, wallExp}`);
- `carve(dir, h)`: the ground lowered to the bed within the half width and to a 0.6 bank slope just beyond; lakes
  carve nothing;
- `freeboard(dir, h, uncarved)`: closes gaps of up to 5 m where the ground lay under the water level just past the
  water's edge (#2524);
- inside the network (private): `valleyLevel`, the gorge head and the lips of falls (#631).

**Waterfalls** (#641): `waterfalls()` lists `Fall{lip, down, top, drop, halfWidth, ...}`; stored `FallSite` data gives
each a plunge pool and floor width. The user's ruling: below a fall the rock decides the shape. Switches:
`terrain.switch-rivers`. The long profile by rock hardness (#2525) is on by default; `RAYLIBGAME_RIVER_PROFILE=0` keeps the pre-profile levels (A/B, `src/engine/rivers.cpp`).

**Queries others use**: `nearest`, `lakeAt`, `checkDownstream`, `longestPath`, `forEachLink`, `stats()`,
`contentHash()`; flow state (`flowOf`, `setReachFlow`, `stepFlow`) is driven by Water.

Rules: water only cuts the ground (`terrain.elevation`). A change in `rivers.cpp` or in any function the build samples
changes the stored network: check `world/rivers-stored` and the join test. Check a river change at several places
along a river, not at its head (`water.gotcha-check-the-spot`). Tests: `terrain.test-map-world-surface`.

**Falls near a point.** `forEachFallNear(dir, reach, fn)`: `dir` is a unit direction and the distance is the chord on the
R-sphere to the lip direction, so a lip's height does not matter. It reads only the pieces indexed in `dir`'s cell, so a
very large `reach` does not return every fall.

**Unit-testing private loops.** The tests in `rivers.cpp` are not friends of `RiverNetwork`. Put the loop body in a
helper in the file's anonymous namespace and call it from both (`GradeProfile`, `KahnTopo`, `UpToSea`, `DownToSea`,
`BackSlopeWalk`). The parent-graph walks are capped or use a visited set (#4042;
`Rivers.CyclicParentGraphLoopsTerminateWithinCaps`): keep a new walk bounded too.

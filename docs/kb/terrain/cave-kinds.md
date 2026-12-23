---
id: terrain.cave-kinds
title: The cave kind table (one source for CPU and shader)
kind: subsystem
area: terrain
topics: [caves, gpu, data-table]
sources: [src/engine/cavekinds.h:CaveKind, src/engine/cavekinds.h:kCaveKinds, src/engine/cavekinds.h:CaveKinds_Glsl, src/engine/cavekinds.cpp, resources/compute/terrain.glsl, "#2431", "#1076", src/engine/voxel.cpp:GatherCaveSegs, src/engine/voxel.cpp:AlcoveSegRecord, "#2528"]
paths: [src/engine/cavekinds.h, src/engine/cavekinds.cpp, resources/compute/terrain.glsl, src/engine/voxel.cpp]
confidence: code-verified
supersedes: [terrain.deadend-tall-flat-fissure]
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
`enum class CaveKind`: Passage 0, Mouth 1, Solid 2, Chamber 3, Cavern 4, Sheet 5, Geode 6, Fissure 7, Alcove 8. A segment's
`kind` travels to the GPU as a float; `CaveKind_Index(float)` clamps it to a table row.

`kCaveKinds[]` has one `CaveKindDef` row per kind with the columns: name, solid, outline, lopsided, rubble,
fixedLevel, floorR, tilt, scaleToPassage, intrude, outcropCap, wander, crease, slot. The CPU distance function
(`src/engine/voxel.cpp:CaveGraphDistance`) reads the table directly.

The shader does not have its own copy. `CaveKinds_Glsl()` generates the GLSL arrays (`kCK_outline`, `kCK_fixedLevel`,
`kCK_solid`, `kCK_crease`, `kCK_slot`, ...) and the shader loader inserts them at `#pragma cave_kinds` in
`resources/compute/terrain.glsl`, where `caveGraphDistance` reads them. This is why the two cannot drift on table
values.

Adding a kind: add a row at the end, and make `CaveCell` emit segments of that kind. If the new kind needs a new
column or new distance maths, change `CaveGraphDistance` and `caveGraphDistance` together, same operations in the
same order, and run `terrain.test-map-gpu-check`.

Unit tests in `cavekinds.cpp` hardcode the table: `CaveKinds.TodaysKindsAndTheirIndex` (9 kinds: count and names) and
`CaveKinds.TheGlslBlockReadsBackExactly` (the generated strings, sized to the row count). A new row or a changed
value updates them in the same change.

**Trap: chamber `outcropCap`.** On the CPU the chamber cap comes from `RAYLIBGAME_CAVE_HALL_NOISE_RA` (default
4.0), the shader reads `kCK_outcropCap`. Change the table value and that default together, or CPU and GPU differ.

**Placed features** (geodes, waterfall alcoves) are emitted in `voxel.cpp:GatherCaveSegs` from river falls and gem formations, outside
the cell loop. `blockCaveSegs` uses that gather, so one emit reaches the CPU density and the GPU block list; only
new distance maths needs a shader twin. Their A/B switches are default on, `=0` off (`RAYLIBGAME_GEODES`,
`RAYLIBGAME_ALCOVES`).

Do not insert a row in the middle (kind numbers are in cached cells and in the GPU records).

**Dead end: a tall passage by a large `flat`** (tried for fault fissures, #1076, with `flat` 6-12). The cave distance
divides the vertical offset by `flat`: a point 30 m above such a segment reads as under 2 m away, so the segment's
reach explodes and far too many blocks list it (cost, and the 256-segment cap, `terrain.cave-graph`). Done instead: the
kind `Fissure` (7) with the `slot` column and its own distance term on the CPU and in the shader (unit test
`Voxel.FaultFissuresFollowTheFaultLines`, scenario `caves/fissure-view`, A/B `RAYLIBGAME_CAVE_FISSURES=0`).

`cavekinds.h` is not matched by the terrain line of
`tools/ci/scenario_map.txt`, so name the cave scenarios yourself when testing a table change.

**Alcove** (#2528, a walk-behind recess at a waterfall lip with a plunge pool; `RAYLIBGAME_ALCOVES=0` turns it off) is
its own distance branch, a plain box with no noise, merged with a plain min; its table columns are all 0. Record
(`AlcoveSegRecord`, `src/engine/voxel.cpp`): `a`..`b` lie along the into-rock axis, centred on the lip
(`lip * (radius + top)`), `depth = clamp(6 + 0.25 * drop, 10, 20)` m apart; `s[3]` roof rise (to the base of the first
hard bed found walking up from 12 m above the lip, up to 8 beds; that base can be under 12 m above the lip), `s[11]` floor drop (floor = pool level + 2 m), `s[7]`
half-width, `s[8..10]` up, `s[20..22]` side.

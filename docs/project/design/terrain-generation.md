# Voxel planet, GPU terrain and erosion

State: Shipped (features.md, 2026-12-08). Area: terrain.
Flag: erosion is the default; `RAYLIBGAME_EROSION=0` turns it off. A/B switches `RAYLIBGAME_ARENA=0`, `RAYLIBGAME_REVZ=0`,
`RAYLIBGAME_GPU_TERRAIN=0`, `RAYLIBGAME_CLIFF_FACES=0`. Tracking: #143 (Plan 6), #148 (Plan 6 step 5, deferred),
#351 (Plan 7 milestone), #586 (Plan 9), #1610 (terrain rendering cost).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- RaylibGame Plan 6, GPU terrain generation and GPU-driven drawing: https://claude.ai/artifact/VJdKtUZEpBg5uefnqewRyZ
- Plan 7, Erosion-shaped terrain and all-voxel water: https://claude.ai/artifact/EXix8zmVSS2WRUSLAsovJg
- Plan 8, continuing work after the overnight session: https://claude.ai/artifact/LFnRaLaCPdgEPsuX7L6dJb
- Plan 9, Pre-bake terrain formations: https://claude.ai/artifact/DtYGaq5ruSCQ2hcfEBKJ2B
- #586 (Plan 9 tracking) issue body and comments; #1610 (terrain rendering cost) issue body
- docs/notes/plans.md, Plan 6 and Plan 7 lines
- docs/notes/decisions.md, "World and rendering", "GL features and streaming", "Rulings 2026-11-22",
  "Rulings recorded 2026-11-27" (Terrain), terrain cost (#1610) line

The water half of Plan 7 (one voxel water field, steady rivers) is in water.md; surface rules after 2026-11-29 are in
surface-model.md; Plan 8's overhanging cliffs are superseded by overhangs.md.

## What it is
The planet is a voxel density field meshed into chunks. Generation and drawing moved to the GPU in Plan 6 (compute
shaders sample the same density function as the CPU, bit for bit; chunks draw through one shared mesh arena and one
indirect draw per pass). Plan 7 replaced noise-only land with a per-world erosion bake, so mountains have ridges and
gullies and rivers run downhill from the highlands. Plan 9 put large geological formations (strata, plateaus, canyons,
faults, folds, karst, volcanoes) into the bake input, so erosion carves them into cliffs, mesas and gorges.

## Design

### GPU generation and drawing (Plan 6)
- One source of truth: the GPU samples each chunk's density block with the same function as
  `PlanetField::baseDensityBlock`. Noise uses the same integer hash and float order on both sides; `sin` and `pow` get the
  same polynomial approximations on both sides (precise plus FMA-refined div and sqrt).
- Changed scope in step 4: the 2D height grid (rivers, lakes, ponds) stays on the CPU (`prepareBlock`); the GPU samples
  only the 3D field from it, in async batches of 32 blocks. A runtime CPU check turns the GPU path off on a mismatch.
- Equality gate: `--test-terrain-gpu` samples 1M points both ways and fails on any difference over 1e-4 density units.
- Collision, digging and fluids keep the CPU field (GPU density is identical, so readback was not needed). The CPU keeps
  its full implementation for far one-off queries (spawn search, map, seeps, islands, tree placement).
- Drawing: one shared mesh arena (vertex and index pages, freed on rebuild); per-chunk data in a storage buffer (model
  offset relative to the render origin, texturing origin, clip bound, LOD level, bounding sphere); a culling compute
  pass per view (main camera and each shadow cascade: frustum, light-box column, distance) writes the indirect list,
  then one `glMultiDrawElementsIndirect` per pass. Per-draw records are instanced attributes picked by baseInstance: one
  path on GL 4.3 and 4.6, no `gl_DrawID` variant. Shadow passes keep a cheap CPU light-column test first.
- Reverse-Z (#135): one main pass into an offscreen float-depth target instead of far/mid/near passes.
- OpenGL 4.3 is a hard requirement (#185); the CPU paths are A/B and debug switches, not support for older GPUs.
- Streaming (#287-#293): at most 96 requests a frame, frees capped at 256 a frame, nearest-first uploads, 4 s node
  retention, persistent mapped readback ring, 16 MB persistent write ring with per-upload fences. GL features are
  detected at runtime (`GL_Caps()`, `RAYLIBGAME_GL_LIMIT=43` forces 4.3 paths). Multi-draw-indirect-count is opt-in
  (measured no gain). Tree shadow casters are sorted per cascade; main-view trees are GPU-culled.
- Preload ring (#262): nodes the LOD would pick from cameras within 300 m of the player along the ground are built and
  kept resident; "Preparing spawn" shows until built (~8 s, ~38k nodes on seed 42); re-centres every 75 m in spare
  time and pauses above 15 m/s. An LRU cache keeps unwanted built nodes (8 M vertices / 40k nodes).
- Terrain detail setting (#297): Low/Medium/High/Ultra = LOD factor 2 / 2.5 / 3 / 4; 2.75 is "Balanced" (#1618). Above
  15 m/s the factor drops to 2 (back under 10 m/s). LOD selection stays distance-based (#1603, #1607).
- Terrain lattice 0.25 m (`kVoxelSize`; `RAYLIBGAME_VOXEL_1M` builds the old 1 m one). Delta chunks hold sparse 4^3
  bricks with a material channel.

### Erosion bake (Plan 7)
- Model: stream-power fluvial erosion with uplift (Cordonnier et al. 2016, FastScape solver). The old noise becomes the
  uplift map; erosion carves it to steady state. Terms: incision `K A^m S` with m = 0.5; deposition where slopes
  flatten; a talus limit instead of diffusion (soft rock ~35 degrees, hard rock ~60 degrees per Plan 9; Plan 7 said
  about 40); glacial term in cold high zones (U valleys, cirques); lithology from the rock and ore fields.
- Grid: the cube-sphere layout of the river network (6 gnomonic faces), sharing face lattices with the height grids.
  A global pass at 200 m (1.33 M cells) to steady state, then a 50 m refinement of the land (24.3 M cells). Ocean cells
  are base level.
- Determinism: basins run in parallel with a fixed partition, no float atomics; the result is hashed and the hash is
  the world fingerprint for multiplayer. Clients load the host's grid, never re-bake; a dedicated server bakes on first
  start. The grid is cached by hash; a missing or mismatched grid re-bakes from the seed.
- Storage: per 50 m land cell, height change (int16 at 0.1 m), drainage area (log uint8), flow direction (3 bits),
  about 3 bytes. In system RAM only, nothing in VRAM. Cache 28 MB before Plan 9, ~35-40 MB after (one byte per fine
  cell for the hard layer's height).
- Runtime: `land()` reads the baked height (bilinear on the 50 m grid) instead of continent, ridge and hill noise.
  Finer detail comes from an erosion-filter noise (gullies 5-100 m) steered by the baked flow and scaled by slope, plus
  the fine detail and rocks, damped near water. All LODs read the same grid. Materials read baked slope and flow:
  scree on talus, sand and gravel on beds and floodplains, wet meadow beside rivers.
- Terrain-first water levels: water only cuts the ground. Lakes take the spill height of the bake's filled basins;
  rivers get a level per reach held monotonic downstream (`min(upstream, ground - drop)`), carved below it, width and
  depth from drainage area; ponds are small closed depressions the bake leaves, level at the lowest rim point. The
  random pond cells, embankments, river bank rule and `broadLand` levels went. (Later pond and river bank rules are in
  surface-model.md.)
- Erosion on other bodies: bodies with liquid water get fluvial erosion; others erode by their own circumstances (talus,
  impacts, ice where cold). Dry-body erosion on every body with any atmosphere, wind erosion on Terra too (#370).
- Terrain v2 (option B, #1964): 100 m bake, dt 4, valleys 15-60 m, river half-width 40 m plus 4x, breach <= 8 m, bake
  version 33 (guesses, to tune in a playtest). Hillslope about 15 (#1884). See biome-variants.md.

### Formations in the bake input (Plan 9)
- The stepped terraces are gone: `ErosionCliffs` (20-35 m treads), `ErosionCliffLip` and the lip data in `Column3D`,
  `terrain.glsl` and `terrain_density.comp`. The GPU density grid shrank from 2 vec4 per node to 1.
- Each formation changes the input height and the rock (erosion rate, standing angle) per cell:

| Formation | Input height | Rock | Result | Size |
|---|---|---|---|---|
| Strata | none | a few thick (40-150 m) warped resistant layers, gently tilted | cliff bands, benches, caprock mesas and buttes | regions 5-20 km |
| Uplifted plateaus | raised flat block 200-600 m | caprock over soft | edge eaten back into cliffs and buttes; canyons | 5-30 km |
| Canyons | carved path 150-800 m wide, 100-500 m deep | soft floor | rivers route along and deepen it | 5-50 km long |
| Fault scarps | step 50-300 m on a long curved line | hard on the raised side | escarpment with spurs, springs at the foot | 10-60 km long |
| Cuestas, hogbacks | none | strata tilted 10-60 degrees | asymmetric ridges | 3-15 km |
| Karst | small rises on tower sites | Voronoi towers in soluble ground | tower fields, dolines, few surface rivers | regions 5-15 km, towers 100-400 m |
| Volcanoes | cones 1-3 km high, calderas | hard lava caps, soft ash | radial gullies, crater lake or caldera rim | 5-20 km |

- Strata carry their own materials (granite, basalt, sandstone, limestone, marble; gems in their host rock, #587).
- Narrow ravines (under ~150 m) stay post-bake and only on ground the bake marks dry (no river within ~300 m); where one
  meets a river it carves toward it as a side gully.
- Post-bake cliff face: on cells the bake left steeper than ~45 degrees in hard rock, the slope inside the cell becomes
  one cliff face with a talus apron below and a ledge above, keeping the cell's mean height and slope. One face per
  cell at the hard layer, wandering with noise, with vertical flutes. Computed on the CPU into the block grid the GPU
  reads (no shader copy).
- Limits: the bake keeps features of ~150 m and up (3 fine cells); rivers follow features of ~600 m and up (3 coarse
  cells). If bake time grows too much, the formation pass can run on the coarse grid and be upsampled.
- New World screen (#504): ocean, mountains, roughness, biome size, resources, erosion on/off and strength (all in the
  bake's cache key), plus "Cliffs and canyons" (0 off .. 2 dramatic, default 1), Karst and Volcanic toggles (default on).
  The preview globe samples the input at ~20 km.
- Gems come only from natural formations (#1474): pegmatite, corundum in marble, volcanic glass and peridot, kimberlite
  pipes, vugs. CPU/GPU parity wherever a formation carves.

### Budgets
- World creation up to 5 minutes once per world (Plan 7, target 2). Measured 104-134 s before Plan 9 (+5-15% estimated
  after). Later load-time targets (2026-11-29, #2412, guesses): new world <= 45 s cold, <= 12 s with a known seed; load
  a save <= 12 s. One content-addressed generation cache for all worlds, newest 10 kept.
- Runtime: nothing may cost per frame or per chunk build beyond what it replaces. Bake RAM <= 64 MB; VRAM +0; the game
  must run on a 4 GB card at minimum settings (#302).
- Measured: Plan 6 walk bench ~300 FPS to 389-420 FPS, per-chunk build CPU 7.6 to 2.7 ms. Eroded terrain chunk build
  3.0 ms against 2.1 ms on noise (#365). Strata cost +10-13% on the near pass (accepted 2026-11-16).

## Decisions
- Plan 6 (2026-11-12/13): whole plan approved; `gl_DrawID` on 4.6 with the 4.3 base-instance fallback accepted (the
  build then used base-instance on both); the CPU path becomes a fallback only. OpenGL 4.3 required (#185).
- Plan 6 step 5 (GPU marching cubes) deferred by the user (#148).
- Plan 7 priorities (2026-11-13): ridged mountains with real valleys; rivers flowing high to low; one water model;
  water never forces the terrain. Budgets (2026-11-14) as above.
- Plan 7 answers (2026-11-14): other bodies erode by their own circumstances; ocean floors are baked too (shelves,
  slopes, submarine canyons); a variety of mountain looks (jagged, mesas, plateaus, escarpments); saves may break until
  long-term playtests start. Large lakes and the sea are infinite sources (see water.md).
- Plan 8 answers (2026-11-14): hemisphere ambient kept (#130); moonlight a quarter, unlit interiors near black (#369);
  dry-body erosion with any atmosphere, wind erosion on Terra too (#370). Plan 8's "cliffs in the 3D band with a lip"
  was replaced by Plan 9 (lips removed) and then by the overhang noise field (overhangs.md).
- Plan 9 (2026-11-15, #586): all five decisions as recommended: remove terraces and lips; formations in the bake input;
  order seeds, strata, plateaus and canyons, then faults, cuestas, karst, volcanoes; a post-bake one-face cliff profile
  on steep hard-rock cells; the "Cliffs and canyons" slider, Karst and Volcanic toggles.
- 2026-11-16 (#586): the strata cost is fine; pre-bake features must shape where water flows (canyons carry rivers);
  bake scale changes and extra passes are allowed while the bake stays under 5 minutes.
- Terrain cost (#1610): MSAA 2x is the default (#1617); detail 2.75 is "Balanced" (#1618); item 3 (far shadow cascade
  caching) dropped (saves at most 0.3 ms, the every-other-frame cascade flickered, #1163); item 2 (upload byte budget)
  measured, does not pay off; item 4 (far terrain shader) done behind a switch.
- 2026-11-27: terrain v2 is option B with the guessed values; hillslope about 15; nightly runs river and surface
  scenarios on seed 2554 as well as 42 (2026-12-04).

## Build status and steps
Plan 6 (#143, closed):
1. Mesh arena and one indirect draw per pass: merged (PR #153). Reverse-Z: merged (#156).
2. GPU culling: merged (#157).
3. Noise and height map in GLSL: merged (#179).
4. Density in GLSL: merged (#179), with the changed scope above.
5. GPU marching cubes: deferred; #148 open (retitled: measured not worth it; materials from the block grid).
6. Density readback: not needed (#149 closed).
7. Full regression both paths: done (#150).
Follow-on streaming stack #287-#293 and preload ring #262: done.

Plan 7 (#351 milestone, still open):
1. Global bake (#355): closed. 2. 50 m refinement and runtime read (#356): closed. 3. Erosion-filter detail and
materials (#357): closed. 4. Glacial and dry-body erosion (#358): closed. 5. Terrain-first levels (#359): closed.
6. One voxel water field (#360): open (see water.md). 7. Steady rivers and local simulation (#361): closed. 8. Gate
(#362): closed; erosion is the default (since #362 per plans.md).

Plan 9 (#586, closed 2026-11-21): #532 seeds, #543 terraces removed, #587 strata, #588 cliff faces, #589 slider, #544
canyons in the bake input, #590 fault scarps, #591 folds, #592 karst, #593 volcanoes, #561, #546, #547, #549: all
closed. Karst "few surface rivers" needed the router to sink drainage (Water); whether that landed is unknown.

#1610 (terrain cost): open; item 1 and 5 settled by #1617/#1618, 2 and 3 closed out, 4 behind a switch.

## Open questions
- Plan 8 asked the user to judge glacier strength and snowline from a capture (#358); no answer recorded.
- #1610: whether item 4 (cheaper far terrain shader) becomes the default; the issue is still open.
- #148: whether to close it (step 5 measured not worth it) or keep it as the chunk build cost item.

## Not reached
- Plan 7's architecture embed and the two prototype maps are pictures, not read.
- features.md says "Plan 9 decisions 1-5 unrecorded"; they are recorded in the #586 body (approved 2026-11-15), though
  not in decisions.md.

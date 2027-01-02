# Architecture notes

Subsystem notes moved out of CLAUDE.md (#1478). Read the entries for the code you touch.

- Erosion (Plan 7): the bake runs on a thread behind a progress screen (the `gWorldGenWait` hook). Cache
  `<save>.erosion` (ERO6) keyed on `ErosionParams` + `kErosionBakeVersion`: bump the version on ANY bake code change,
  or stale bakes load. The 3D band's `Column3D` (mask, f) must match `terrain.glsl` / `terrain_density.comp`
  bit-exactly (the grid is 2 vec4 per node; the second is unused since the cliff terraces and lips went, #543);
  `--test-terrain-gpu` checks it. Plan 9 (#586): steep terrain comes from formations in the bake input, not post-bake steps.
- Sky light: `fragSky` from depth below the surface, times a short-ray openness probe (#369: terrain via chunk
  samples, parts via plot cells); `RAYLIBGAME_SKY_PROBES=0` for A/B. Moonlight scale defaults to 0.06 (#1166; 0.09 #1117, 0.12 #897, was 0.25; Settings > Brightness offsets the exposure, -1..+1 EV)
  (`RAYLIBGAME_MOONLIGHT`). Night light = that moonlit-sky ambient alone: the fixed 1/255 base ambient fades out under the
  air (#897: it was a ~10/255 floor that hid the moonlight setting; `RAYLIBGAME_AMBIENT_BASE=1` = before). Within 40 m
  under the surface, cave mouths and shafts get at least 0.6 x (1 - depth/40 m) of their open sky (#898; `RAYLIBGAME_CAVE_MOUTH_SKY=0` = off;
  `RAYLIBGAME_SHOW_SKY=1` draws fragSky as grey).
  Captures at a spot: `--load --shot-cave-mouth` with `RAYLIBGAME_MOUTH_AT="lat lon h"` and `RAYLIBGAME_MOUTH_VIEW=in|out`.
- HDR (#131, scenetarget.cpp): the scene target is RGBA16F; world shaders still write display-encoded colour (pow 1/2.2),
  now unclamped. The composite decodes, applies auto-exposure (log-average of a 64x36 sample grid, never brightens:
  nights stay as tuned), tonemaps (default "knee": today's look up to 0.8, highlights roll off; RAYLIBGAME_TONEMAP=neutral|agx|aces|clip)
  and re-encodes. RAYLIBGAME_HDR=0 = the old RGBA8 target; RAYLIBGAME_EXPOSURE_LOG=1 prints exposure/luminance.
- TAA (#1924, B1 #3410, B2 #3430; taa.h/.cpp, scenetarget.cpp, resources/post/taa.fs): `--aa taa` (settings value 4, file only until
  B7) is an Anti-aliasing mode, not the default: one sample, the projection jittered (Halton, `m8`/`m9`), and `SceneTarget_End` resolves
  the composite (tonemapped, render size) against two R11F_G11F_B10F history textures: 3x3 un-jitter (Gaussian), camera-only
  reprojection with `SceneTarget_TaaReprojection()` and the nearest depth, Catmull-Rom history, YCoCg variance clip (`RAYLIBGAME_TAA_CLIP`,
  1.25), disocclusion by last frame's depth (`RAYLIBGAME_TAA_DEPTH=0` off), current weight 0.07 (GUESS); then the upscale pass draws it to the window. No per-object motion vectors: movers trail
  faintly. `RAYLIBGAME_TAA_JITTER=1` = jitter and bookkeeping without a resolve (B1), `=0` in the mode = the jitter held at zero,
  `RAYLIBGAME_TAA_DEBUG=1` = red where history was clipped, magenta where rejected (feeds back into the history: a view only).
  Frames differ by design under the jitter: compare TAA captures with the jitter held or not at all. Tests: `render/taa-resolve`.
- Physical sky (#142, skyphys.*): Hillaire LUTs over an Earth-sized air shell (terra's 25 km of air is too short a path for red
  sunsets); the sky and the haze colour (not its amount: ~35 km visibility) come from it, 35% toward the old palette. On by
  default (user, 2026-11-18); RAYLIBGAME_SKY_PHYS=0 = the old analytic sky and haze. Tint/exposure: RAYLIBGAME_SKY_PHYS_TINT / _EXPOSURE.
- Multiplayer phase 1 (#304, PRs #435, #438, #440, #442): gameplay runs in fixed 60 Hz steps (`simclock.h`:
  `SimTime()`/`SimDt()`, never `GetTime()` in sim code; the camera interpolates the player by `SimAlpha()`; mouse look is
  per frame). Gameplay reads `PlayerInput` (`playerinput.h`; `PlayerInput_Step()` in steps, `PlayerInput_Frame()` for the
  per-frame tools), never `IsKey*`/`IsMouse*`. Per-player state lives in `PlayerSession` (`player`, `inventory`, ... are
  references to `LocalSession()`'s members). Replication refers to `NetId`s (`netid.h`): bodies by creation order, ring
  rocks by name hash + index, animals/vehicles/stations allocated and saved. Benches can find a frame with no sim step:
  wait a little after a teleport before reading `grounded`. Transport (#310): `src/engine/net.*` over GameNetworkingSockets,
  only with `-DENABLE_GNS=ON` after `tools/build_gns.sh` (~2-7 min) builds protobuf 3.21 + GNS 1.4.1 (pinned, w64devkit, BCrypt) into the gitignored `deps/gns/install` (the default GNS_ROOT;
  +4 MB exe), else stubs; `--test-net` (loopback echo) SKIPs without it. `gNetRole` (net.h): Offline/Host roll gameplay
  and world events (meteor showers are one world-wide event, #316), a Client applies what the host sends. Dedicated server
  (#311): `--host <save> [--port N] [--seed N] [--autosave-minutes N]` loads the save (keeping its seed) or creates it (the
  --seed, else a printed random seed), autosaves every 30 min (0 = off) and on shutdown, runs `--headless` and answers "join" with
  the JoinInfo + shower (src/space/hostserver.*); `--test-host` (loopback client; SKIP without GNS), `--test-shower`.
- Inventory: `Inventory::kGrid` (50) grid cells drawn 10 wide, then 10 hotbar cells (50-59), then the off hand (60)
  (#495; `kOldGrid` = 45 for old saves). Chests have as many cells as the grid. `Hotbar_Bind` moves a stack (items must
  be carried); `Inventory::preferred` = the selected hotbar cell is used first.
- Streaming budget (#1202): chunk work per frame is capped by a time budget (`RAYLIBGAME_STREAM_BUDGET=0` = off,
  `_BUSY=0` = the old frame-time measure). Anything the player must see at once bypasses it: closing the telescope
  hit 300 ms frames until zoom changes went urgent (#1424/#1441).
- Shader compiles (#1386): compute shaders compile asynchronously where the driver supports it
  (`RAYLIBGAME_ASYNC_SHADERS=0` = off; off by default on the headless Linux platform, where NVIDIA's driver does the
  work on the first status read anyway). `RAYLIBGAME_COLD_SHADERS=1` forces a cold compile to measure it: a cold cache
  is ~2.9 s for fluid_step.comp + 2.5 s for terrain_density.comp here, ~37 s on the runner (#1047).
- Fluids: the U-bend pressure pass (#1168/#1395) runs in both kernels and is on by default since #1898
  (`RAYLIBGAME_FLUID_PRESSURE=0` turns it off; fluid/u-bend-off is the baseline). True compression (over-full cells) waits
  for #642's 16-bit fill. CPU and GPU kernels must agree (`RAYLIBGAME_FLUID_TRACE=1` = the parity trace, #968). Rivers
  are infinite carved water with no dry reaches: a dry river bed is a bug (#1438). Shore stripes while a channel fills
  (#1091) are a moving flow pattern held by two deliberate rules (giver-not-resting, minSpread), parked for a spreading
  design.
- Water surface tiles (#3450, phase 1 of #3449; `RAYLIBGAME_WATER_HF=1`, default off, nothing drawn yet): per brick a tile
  of 16 x 16 column records (bed, surface, kind, class: `FluidKernel::ColumnRecord`, layout in fluidkernel.h), the last two
  writes. The GPU's flow pack (`fluid_flowpack.comp`) writes the tiles of the bricks a dispatch lists; the publish computes
  the same records on the CPU and uploads them for the rest (CPU mode, sleeping bricks, a fresh tile). The two rules must
  return equal words: `fluid/column-records` (`RAYLIBGAME_WATER_HF_CHECK=1` compares every tile every lockstep tick).
- Water height surface (#3451, phase 2 of #3449; `RAYLIBGAME_WATER_HF=1` and `RAYLIBGAME_WATER_HF_DRAW=1`, both off by
  default): `WaterHF::Draw` (waterhf.cpp, from `Planetoid::drawTransparent` before the chunk water) draws each tile within
  56 m (GUESS) as 256 quads, one per simple column; `resources/water_surface.vs` reads the tile buffer through a buffer
  texture and resolves each corner from the four columns round it, across brick borders through the tile's neighbour
  words and one brick layer up or down. The corner rule is the sheet rule (#3531, `sheetCorner`): one height for every
  column round the corner, the mean of the simple surfaces there (on a slope the mean bed plus the mean depth, on a pool
  the level); at a real drop (the lower surface 1 to 2 cells under the higher bed, GUESS) the lip, so the lower column's
  quad closes the drop; a film beside the sheet counts with its surface; at a dry column a sheet under 6 to 12 cm (GUESS)
  tapers to its bed (a dry column's ground is not in the record). `RAYLIBGAME_WATER_HF_JOIN=1` draws phase 2's rule
  instead (the miplands join rule, MIT: notice in the shader and THIRD_PARTY_NOTICES.md), which fits pools only;
  `water.fs` shades it (program `Scene::waterSurface`, which gets every uniform `water` gets). Tiles are placed from one
  anchor per body under `localModel` (doubles), offsets in floats. A brick's "up" is its site's up (the radial direction
  at the site's origin), up to 256 m / radius off the local radial at a site's edge. No hand-over yet: the marched mesh
  still draws everything, and the stencil lets the grid (drawn first) show where both are. Not yet: blending between
  ticks (phase 3), films drawn themselves (phase 5). C++ twin `WaterHF::CornerAt`; scenario `water/height-surface` reads
  the drawn vertices back (transform feedback) and compares.
- Water hand-over (#3453, phase 4 of #3449; `RAYLIBGAME_WATER_HF_HANDOVER=1` with the draw switches, default off; `Fluid::SetSurfaceHandOver`
  for tests). The published brick carries `hand` (a bit per column: simple and the brick holds a tile; fluid.cpp `handOverMask`,
  from the CPU records, so a store out of tiles leaves the column to the marched mesh); `MeshChunkWater` flags a vertex when
  its column's bit is set and its gradient normal faces up (texcoord y + 0.125, `ChunkMeshData::waterHandVerts`; the flags
  are in every mesh built while the draw switches are on, so the switch needs no remesh). A change of a column's bit makes
  a published copy of the brick and, with the switch on, redraws the chunks over it. `drawTransparent` then draws the
  tiles among the chunks, nearest first (`WaterHF::Prepare` / `DrawTiles`; a nearer marched fall or complex column claims its
  pixels before a pond behind it, one water layer a pixel by the stencil), chunk water inside the tiles' range draws with
  `hfMode` 1 (`water.fs` drops fragments whose three vertices are flagged), and the chunks that did draw again with `hfMode`
  2 afterwards: the flagged surface only where nothing claimed the pixel. That second pass is the fallback for a stale flag
  (the column stopped being simple), a tile out of view or out of capacity (4096) and a buffer that cannot be a texture:
  never a hole. Scenario `water/height-surface-handover` (water coverage of four draws within a few per cent).
- Fly camera (#1436): on the frame its follow mode flips (spinning frame <-> centred at 2 radii) or its reference body
  changes (SOI), it is carried with the body and mode it was recorded in; skipping that carry left it a frame of orbital
  motion behind (3 m hops at the moon).
- Factory (#997): machines sleep when idle (`RAYLIBGAME_FACTORY_SLEEP=0` = off), distant factories run as a summary
  sim (`RAYLIBGAME_FACTORY_SUMMARY=0` = off), worker threads <= 4 and <= half the cores (`RAYLIBGAME_FACTORY_WORKERS`). `RAYLIBGAME_FACTORY_TIMERS=1` logs tick phases, slow ticks and layout apply times (#4876).
- Multiblocks in the factory (#1429 PR 4): controllers and hatches are factory machines. `Factory::Sync` sends each formed
  structure (`Multiblock_Members`: its hatches, its tier from `volts`) in the layout; a formed or unformed list resends it
  (it changes no part version). `MbStep` runs a structure's jobs (parallel recipes): inputs claimed and output room
  reserved at the start, energy through energy hatches (`MbDemand` before the power step, `MbTakePower` after), shared
  hatches in round-robin. A plot with a formed structure stays out of the summary sim (far: the 20-tick step).
- Multiblock ghost and parts list (#1429 PR 5): `Multiblock_Plan` turns a validation into the part for each open cell and the
  totals (hatch spots get hatches while a kind is under its minimum, else the fallback casing). The ghost is view state
  only (buildtool.cpp, keyed by the controller's cell, no protocol): E on a controller toggles it, the wrench shows the last
  aimed one. I ("Craft missing") calls `GameUI_QueueToHold`, which plans each item on what the earlier plans leave;
  ingredients of other needed items go last (`CraftOrder`), so joined requests plan the same on the server.
- Weather captures: `RAYLIBGAME_WEATHER_FORCE=0..3` (clear .. storm).
- Caves (Plan 10, #615): all cave carving is `PlanetField::caveDistance` (voxel.cpp) and its bit-exact twin in terrain.glsl; change both
  together. `--cave-stats R [D]` (counts, the trench metric, a density hash that refactors must keep), `--test-caves` (fly into the nearest
  mouth). Graph tunnels (step 2 #995, on by default since step 3 #1022; `RAYLIBGAME_CAVES=0` = the old noise caves): per-256 m-cell passages,
  per-block segment lists (6 vec4 each, to the GPU at binding 4; <= 32 a block, else the CPU path); `RAYLIBGAME_CAVE_ABUNDANCE` 0-2 (the New
  World slider to come). Shapes (#1022): the segment's bore is the skeleton; heavy 3D noise only grows the wall inward (none inside half the
  bore), looked up squeezed radially (x0.1) so there are no voids behind the faces; ~9 m rock forms with ~3.2 m hard-edged creases
  (`RAYLIBGAME_CAVE_WALLS=0` = the first merged ~3 m / ~1 m walls). Mouths only in real faces (5 m+ rise within 10 m, no tors in
  front). Karst (#1052): dolines in karst country are sinks (shaft, river passage down the drainage, keyholes, mazes, resurgences);
  `RAYLIBGAME_CAVES_KARST=1 --test-caves` finds one, `RAYLIBGAME_CAVES_INSIDE=1` starts in a passage. Chambers (#1058): at deep passage
  vertices (segment kind 3: a level floor), with solid boulders and columns; graph mode has no noise caverns. Lava tubes (#1063): on
  volcano flanks, kind-3 tubes 5-25 m down with ledges, skylights and an exit; `RAYLIBGAME_CAVES_TUBE=1 --test-caves` finds one. Noise factors include each noise's own base frequency (1/70-1/700: forgetting it makes every term constant). Captures:
  `RAYLIBGAME_CAMERA_LIGHT=1` (a light at the eye), `RAYLIBGAME_CAVES_VIEW=front` (eye-level frontal approach), `RAYLIBGAME_CAVES_MOUTH="x y z"`
  (that mouth, at any abundance). In GLSL, store every a*b+c handed to a function (xdiv, xsqrt, fractal) in a `precise` variable first.
- Terrain internals still worth knowing: `PlanetField::rockFeature` (tors, boulders) and `terrain3D` (the 3D band);
  SSE2 `SimplexNoise::noise4` is bit-identical to `noise()` (`--profile-density` checks it); static water feeds only
  dug cells, and ponds are taken over by the fluid sim (`PlanetField::claimPond`) and become finite.


## Saves and migrations (#1693)

- **One version**: `kSaveVersion` in `src/engine/saveversion.h`, written as the world file's first line (`RAYLIBGAME_SAVE 14` on
  2026-12-04: 14 added the `part_palette` line, #1881); the player record has its own `kPlayerRecordVersion`
  (`RAYLIBGAME_PLAYER 1`). `kOldestSaveVersion` (13) is the oldest world file that opens (13 migrates to 14 on load); older
  ones are refused ("This save is from an older build (version N); saves from version 13 on load."), as is a newer one
  ("made by a newer build ... reads up to 14"). Both refuse before anything is touched; `LastLoadError()` has the
  message (the menu's load toast shows it).
- **The readers know only the current format.** Section tags (`plots5`, `planetoid`, `extras`...) stay as checks, not versions.
  `Save_LoadingVersion()` is the format being parsed (after migration, the current one).
- **Loading an older save** (`LoadWorldSave`): the existing backup is taken first, as `<save>.backups/pre-v<from>-<date-time>/` (the newest-5 rotation never prunes `pre-v` folders), the file's lines go through
  `Save_Migrate` (`src/engine/savemigrate.cpp`, the table `kWorldStepTable`, read through `kWorldSteps`) into `<save>.migrating`, which the one reader parses and
  then deletes. The file on disk is untouched; the upgraded save is written by the next normal save. Data a step makes meaningless
  is removed with `ctx.drop("what")`: logged, and one toast after the load ("Save upgraded from version N; dropped: ...").
  A multiplayer client (`gNetRole == Client`) never migrates and never autosaves (the autosave in main.cpp is gated on it): the host's
  save is the only one. Player records: `PlayerRecord_Migrate`, same shape (`ReadRecordInto` runs it for a record below the
  current number; a record from a newer build is not read and the next save keeps it as a `.bak`).
- **To bump the version**: change the format; add a step `{ N, "what it does", Step_N_to_N1 }` to `kWorldStepTable` (the commented example
  in savemigrate.cpp), a function over the text lines that turns format N into N+1 (rewrite lines, `ctx.drop` what no longer means
  anything); set `kSaveVersion` to N+1; reserve nothing else. Binary region files keep their own magic (RGN5; older ones skipped
  with a warning): a region change adds its step beside the world file's. Then make a golden save with the new build:
  `$GAME --seed 42 --scenario saves/golden-write --scenario-out <dir>` and commit `<dir>/saves/golden-write/golden-vN/` as
  `tests/saves/vN/`. `saves/golden-load` (scenario, runner or local) loads every `tests/saves/v*/` through the chain and checks the
  facts in each `facts.txt`; keep the old directories, they are the test that old saves still open.

## Spell editor and HUD plate (#2598)
- `spelleditor.h/.cpp` is the pure model (no ImGui, unit tests `SpellEditor.*`): pin kinds, node and pin geometry in cells, hit-testing, wire rules (a Flow output holds one wire and a new one replaces it; Deliver and Event any number), delete rules, loop marking, the compile check after every change, the texts (auto name, step line, budgets, HUD line) and the drafts per (item, book, slot).
- `spelltab.cpp` draws it (`GameScreen::Spells`, shown with magic): ONE InvisibleButton under the whole canvas takes the mouse and the model hit-tests it (not a button per node); parameter fields are DragInt with `NoInput`, so the tab has no text field and Tab/E keep closing the window (spike S6). Delete is guarded by `WantTextInput`. Colours and sizes only from `spellstyle.h`, icons from `spellicons.h`.
- Inscribe and Clear slot call `SpellHost_ApplyEdit` offline and on a host, `NetClient_SendFocusEdit` on a joined client (the FocusSlot answer rekeys a plain copy's drafts to its new book). Drafts of a copy that left the inventory are dropped while the tab is drawn.
- The HUD plate (`MagicSight_DrawHUD`): slot number, the next step's carrier and effect icons, the auto name, a pip per step when the spell has several. A joined client is not told the deck position: it shows step 1.
- Scenario `ui/spell-editor` opens the tab, builds a spell with the model calls, inscribes and casts it; the mouse on the canvas is not driven by any test.

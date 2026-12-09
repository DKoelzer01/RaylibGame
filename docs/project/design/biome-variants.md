# Biome variants and terrain v2

State: Shipped (features.md, 2026-12-08), but see Build status: #1964 and most of its sub-issues are still open.
Area: terrain. Flag: -. Tracking: #1964 (biome variants), #1977-#1990 (its 14 sub-issues), #2032 (biome tints), #1995
(tree species and shapes).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Biome variants and terrain v2 (#1964): https://claude.ai/artifact/5ajPzE3GJb5QVvXc5tneyQ
- #1964 (biome variants) issue comments, including the user's rulings of 2026-11-27; sub-issue states via gh api
- docs/notes/decisions.md, "Rulings recorded 2026-11-27" (Terrain, Biomes and foliage), "Plan 5 answers"

## What it is
The 11 land biomes (Ocean stays one type for now) become types, and each type gets 2-4 variants: 34 variants (3.1x)
plus 4 rare ones. Each variant has its own landform, flora mix, fauna, resource lean and one signature feature. The type
is picked by climate exactly as before; a second noise picks the variant inside it, so type borders do not move.
Terrain v2 (option B) keeps a coarse erosion bake and computes finer detail at chunk time, so most variant landforms
can be tuned live. The bake and the biomes shape each other in two passes.

## Design

### Before variants
One climate lookup (temperature from latitude, 6.5 C/km lapse and 4.2 km noise; moisture from 3.2 km noise) picked 1 of
12 biomes by hard thresholds, with a 90 m jitter interleaving borders over 100-150 m. `land()` never read the biome;
only `biomeShape` (9 m dunes, swamp floors) and a ruggedness scale did. One surface material per biome; 5 tree species;
6 ore kinds with no biome input; per-biome numbers scattered over several files.

### Variant table (approved as the starting set, 2026-11-27)
The first variant of each type is the old biome. "Needs": today = 2D height or flora on current terrain; 3D = a density
change with a GPU twin; v2 = best on terrain v2. Creatures marked new reuse existing models recoloured and rescaled.

| Type | Variants (landform; signature; needs) |
|---|---|
| Forest | Mixed woodland (rolling hills; woodland ponds); Birch grove (gentle, birch 80%; white-trunk stands, clay at ponds); Old growth (giant oak/maple XL x3, moss boulders; fallen giant logs, hardwood); Maple hills (steeper, fold ridges, maple 70%; autumn-red valleys, copper lean). All today. |
| Meadow | Grassland (flat build land); Flower meadow (flower carpet, beehive bushes; honey, dyes); Chalk downs (rounded limestone hills, lone oaks; dolmens and stone circles as POI; limestone, flint). All today. |
| Swamp | Reed marsh (floors 2-5 m above sea; open water channels; clay, mud); Mangrove (warm coast, tidal flats, new stilt-rooted tree; salt, tannin; today + new tree); Peat bog (cool, string-bog ridges under 1 m; peat fuel, bog iron). |
| Taiga | Spruce taiga (dark canopy); Pine barrens (sandy, low dunes, pine 80%; silica sand, resin); Burnt taiga (snags, fireweed; charcoal); Muskeg (kettle ponds, hummocks, new moose; peat, bog iron; today + ponds). |
| Tundra | Stony tundra (gravel); Polygon tundra (ice-wedge polygons 10-30 m, rare pingos 10-40 m with a cave, caribou; 3D); Lichen heath (boulder fields, glacial erratics, granite). |
| Alpine | Bare peaks (above 850 m, mountain goat, more deposits); Krummholz slopes (tree line, new stunted tree; resin); Cirque lakes (overdeepened cirques, tarns under cliffs; ice, quartz; v2). |
| Polar | Ice sheet (whiteout plain); Frozen coast (sea ice, pressure ridges, ice cliffs, seal; fish, oil; 3D). |
| Desert | Sand sea (9 m dunes; silica sand); Rocky hamada (stony caprock plateau, wind-carved rocks, lizard; copper, iron lean); Salt flats (dead flat playa; salt, potash). |
| Badlands | Rill badlands (gullies 2-20 m apart; clay, coal seams; v2 gully filter); Mesa country (caprock mesas and buttes 100-300 m; copper, bauxite lean; today); Red canyon (incised canyon in banded rock, real strata; iron; v2 + #1963). |
| Savanna | Grass savanna (big herds); Acacia woodland (new flat-topped acacia, 40% cover; hardwood); Kopje country (granite inselbergs, baobab-like tree, big cat; granite, tin; rock features). |
| Jungle | Lowland rainforest (new 40 m emergent kapok, monkey; rubber, latex); Karst towers (tower karst weighted to jungle, cave entrances; limestone); Cloud forest (steep, above 400 m, moss-hung trees, tree ferns, tree frog; rare herbs). |

Rare variants (all four approved), each with an object set found nowhere else; target 2-6 per world, at least 3 km
apart (guess): basalt columns (warm types near a volcano; basalt, sulfur), giant fungus grove (swamp, old growth; 20 m
mushrooms; spores for magic), petrified forest (desert, badlands; quartz, agate), ice spike field (polar, polygon
tundra; 15-50 m spikes; ice, crystal).

### Picking a variant
- Type: `biomeOf(climate, elevation)` unchanged, including the 90 m jitter.
- Variant band: a per-world variant noise V in [-1, 1] at ~2.5 km (guess). Each type splits V into bands by the
  weights in biomes.txt (for example Forest: mixed 40, maple 25, birch 20, old growth 15), with band edges through the
  noise's measured distribution so area share matches weight. Patches 1-3 km inside 2-5 km type regions.
- Gates: mangrove needs a warm coast under 20 m elevation; cloud forest over 400 m; krummholz the 150 m under the 850 m
  alpine line; peat bog the cool half of swamp. A failed gate falls to the next band.
- Rare variants: a 6 km site lattice; each cell rolls once per world for a 400-900 m disc if its host type is there;
  ~1.3% per cell gives 3-5 sites per kind over ~45,000 km^2 (guess). A lattice guarantees count and spacing.
- Everything is a pure function of position and seed: nothing is saved or sent. 2D variants run on the CPU; a variant
  that changes 3D density needs V in `terrain.glsl` too (`--test-terrain-gpu`).

### Transitions (widths guess)
| Layer | Between variants | Between types |
|---|---|---|
| Height (2D landform) | terms weighted by a smoothstep of band distance over ~300 m | today's interleave; landform terms fade by the same weights |
| Trees and bushes | species weights and density cross-fade over ~200 m; per-cell hash picks | today's jitter |
| Ground cover, surface material | hash-dithered, no colour blend | today |
| Grass and leaf tint | variant tint offset blended into the packed climate per triangle | today |
| Fauna | spawn weights lerped by band weight | today |
| Resource leans | hard per 48 m deposit cell by the cell centre's variant | same |
| Rare sites | core disc, then a 100 m fade ring | n/a |
Later (S): border belts as content (forest-edge shrubs, savanna parkland, dwarf spruce between taiga and tundra).

### Data: resources/data/biomes.txt
- One block per variant (`variant <type>.<name> | weight | gate | rare`), with name, trees (species weights), density,
  ground cover multipliers, fauna spawn weights, ore deposit weights (x0.5-3), surface resources, a named landform with
  parameters, tint offset and pond chance per 260 m cell. Type thresholds stay in code (the GPU twin needs them).
- animals.txt biome columns accept a type (every variant) or `type.variant`; ambience.txt and music.txt keep type keys
  with optional variant overrides. Landforms stay code. Variants that change bake inputs bump `kErosionBakeVersion`.

### Resources (Progression's guesses, not ruled except rubber)
Lean, never lock: no variant is the only source of anything; leans up to 3x. Rubber and sulfur matter for tiers 1-4.
Peat fits a bog lean, quartz a desert or silica lean; salt is cosmetic for now. The rotary sieve should later read
"deposit weights at a position" from the variant (sub-issue 6 provides it). Rare earths left out.

### Terrain v2, option B
- Keep the coarse bake, replace the 50 m refinement with detail computed per chunk (a per-point erosion filter, Johansen
  2026, MPL-2.0 in its own file, plus derivative fBm on flats, masked by coarse drainage), and keep one routing-only 50 m
  flood so rivers and lakes stay bake-native. The refinement was ~82% of cell-steps; B removes ~80% of them and ~48 MB
  of cache (inference). The coarse-step cut of #1957 folds into B.
- Values ruled 2026-11-27 (guesses, tuned later in a playtest): 100 m bake, dt 4, valleys 15-60 m, river half-width
  40 m plus 4x, breach <= 8 m, bake version 33. The plan page says "keep the 200 m bake"; the later ruling and code
  use a 100 m coarse grid.
- Variant landforms on B: chunk-time (live tuning) gully density and depth, the fade target on flats, microrelief;
  coarse bake inputs (re-bake) erodibility, talus and creep per variant in `SetRock` and karst, caprock and volcano
  weights; 3D density (GPU twin) ice-wedge polygons, pingos, pressure ridges, kopje boulders, rare-site objects.
- Option A (faster full bake) is not the direction; option C (hydrology first) would break the bake-native lakes and
  rivers rulings.

### Two-way coupling (in scope since 2026-11-27)
- Biome shapes the bake (#1990): a pre-bake type estimate from climate and elevation sets per-type and per-variant
  erodibility, talus angle and creep in `SetRock` (soft badlands rock, mesa caprock, glacial overdeepening on alpine)
  and coarse landform weights. Bumps `kErosionBakeVersion`; the hash must match on Windows and Linux.
- Bake shapes the biome (#1989, absorbs #1950): drainage, filled cells (wetness) and slope gate the types (swamps only on
  flat wet ground, meadows biased to flat land, badlands on high-relief soft rock); erosion depth and glacial weight
  steer variant bands (peat bog and muskeg in filled basins, rill badlands where erosion is high, cirque lakes under
  glaciers). This pass can move type borders; #1882 biome shares over 8 seeds and #1883 spawn scoring guard it.
- Variants do not wait for v2: the axis, flora, fauna and resources ship on today's terrain.

## Decisions
- 2026-11-26 (#1964): "Increase biome variety greatly, at least 2-3x the number of biomes. The current biomes stand as
  high-level biome types; specific biomes are variants, with unique flora, fauna, terrain and resources." P1, XL.
- 2026-11-27 (#1964, section 9): keep the variant table as the starting set (table-wide guess marks lifted; values tuned
  in playtests); all four rare variants; ocean variants later; variant names show in the UI; reuse existing creature
  models for now; terrain v2 is option B; latex at 1/3 the jungle rate from old-growth, mangrove and acacia trees (a
  per-variant chance in biomes.txt); scope includes the two-way bake-biome coupling.
- 2026-11-27 (decisions.md): option B is the default with the guessed values above; hillslope about 15 (#1884); ponds
  on B come from the 50 m routing (coordinator default, revertible; #2039); every biome gets its own grass and foliage
  tint (#2032); trees blocky low-poly with more structure, shapes per species, seeded variants and size classes, bark
  and bush textures, Blender allowed (#1995).
- Order (user, 2026-11-27): #1977 and #1979 first, then B (#1988) with the coupling (#1989, #1990) designed alongside,
  then the rest in table order.
- Earlier: Plan 5 B (2026-11-12) set the 10 biomes, 2-5 km regions, save-breaking fine.

## Build status and steps
| # | Work | Issue | State |
|---|---|---|---|
| 1 | Variant axis and biomes.txt loader; variant in F3 readout, map and `--bench-biome` | #1977 | closed |
| 2 | Flora palettes per variant | #1978 | closed |
| 3 | Per-instance tree variation in trees.vs | #1979 | closed |
| 4 | Variant landforms on today's terrain (2D) | #1980 | open |
| 5 | New tree species (acacia, kapok, mangrove, krummholz, snags, baobab, tree fern) | #1981 | open |
| 6 | Resource leans per variant and the deposit-weights API | #1982 | open |
| 7 | Fauna per variant, then new creatures | #1983 | open |
| 8 | Small-pond feature (lobed ponds) | #1984 | open (the surface model reduces it to pond shapes on stored sites) |
| 9 | 3D microrelief with GPU twin | #1985 | open |
| 10 | Rare variants (site lattice and 4 object sets) | #1986 | open |
| 11 | Variant names in the UI and ambience overrides | #1987 | open |
| 12 | Terrain v2 B prototype on one face | #1988 | closed (B is the default) |
| 13 | The bake shapes the biome | #1989 | open |
| 14 | The biome shapes the bake | #1990 | open |
Related: #2032 (biome tints) open, #1995 (tree species and shapes) open, #1914 (bake time on a low-end laptop) open.

## Open questions
- Progression's resource leans (2026-11-26) are guesses the user has not ruled on, except rubber.
- Whether features.md's "Shipped, no open issues" should read Building: 10 of 14 sub-issues and #1964 itself are open.

## Not reached
- The research input on the share (`claude-media/research/2026-11-27-r-8d349add-*.md`): not read from here.

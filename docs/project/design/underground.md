# Caves and underground

State: Building (features.md, 2026-12-08). Area: terrain.
Flag: graph caves on by default since Plan 10 step 3; `RAYLIBGAME_CAVES=0` gives the old caves. A/B switches include
`RAYLIBGAME_CAVE_BANDS=0`, `RAYLIBGAME_CAVE_CONNECT=0`, `RAYLIBGAME_CAVE_CHAMBERS=0`, `RAYLIBGAME_CAVE_FISSURES=0`.
Tracking: #615 (cave overhaul, Plan 10), #1465 (underground generation plan), #2070 (caves to the mantle), #1467 (ore
vein families), #1468 (underground structures), #1471 (cave variety), #1952 (one depth table), #2071 (ore drill),
#2072 (ruin caches), #1472 (gas and heat), #1469 (lava fluid), #1470 (aquifers and flooding).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Plan 10: Underground Overhaul: https://claude.ai/artifact/QGXa3ZJ6pU2wSu617hKNAw
- Underground Overhaul Plan (web page): https://claude.ai/artifact/7udTf9tKSpZxUZD4zZogYC
- #1465 (underground plan), #2070 (caves to the mantle), #1467 (vein families), #1468 (structures), #1471 (cave
  variety), #615 (cave overhaul) issue bodies and comments
- docs/notes/decisions.md, "Rulings 2026-11-19 to 2026-11-21" (underground plan), "Rulings recorded 2026-11-27"
  (Underground), "Rulings 2026-11-22" (volcanoes, cave species), #1740 creature lifecycle line
- code_grep on staging (770d59b8) for the cave switches; issue states via gh api

## What it is
Caves are explicit, seeded passage graphs instead of noise zero-crossings: per region cell the CPU builds segments
(capsules with a radius at each end and a cross-section type) from the seed, the strata and the baked elevation; a
block gets the segments that touch it and the GPU evaluates the same `caveDistance` formula, bit-exact. Cave types
follow geology (karst rivers, lava tubes, fault fissures, chambers, background tunnels), mouths are designed, and the
network reaches from 25 m under the ground down to 20 m above the mantle in three depth bands. The wider underground
plan (#1465) adds GregTech-scale ores in vein families, two eras of ruins with caches, lava, gas and heat hazards, and
drills and contraptions for the deep.

## Design

### Cave types (Plan 10)
| Type | Where | How it is built | Cross-section | Size |
|---|---|---|---|---|
| Karst river caves | karst province (#592), limestone | from a sink (doline or swallow hole) falling 1-5% along drainage to a resurgence 0.5-3 km away; side branches form mazes | round tubes below the old water table, keyholes above, low crawls | 2-12 m wide, 2-25 m high; some 30-60 m halls |
| Lava tubes | volcano flanks (basalt) | one sinuous passage down the flank, 5-25 m under the surface | flat floor, arched roof, wall ledges | 4-15 m wide, 3-10 m high, 0.3-2 km long |
| Fault fissures | fault (#590) and canyon (#544) lines | segments along strike stacked into tall slots | tall wedge, wider at top, choked with blocks at the ends | 1-4 m wide, 15-60 m high, 100-600 m long |
| Chambers | deep (40 m+) karst junctions; rare elsewhere | ellipsoid flattened along the local vertical, domed roof, breakdown floor | wide and low | 30-150 m; rare 300 m halls |
| Background tunnels | all land, 25 m+ deep | noise network kept so digging finds caves; radius 2-8 m, local-up flattening, never reaching the surface | varied ellipses | 2-8 m radius |

- A 1-2 octave warp roughens walls. Random choices happen only on the CPU; bit-exactness covers only the distance
  formula. Region weights (karst, volcano, fault, mouth eligibility) ride in the terrain grid's free per-column value.
- Per block at most ~32 segments, else the block takes the CPU path (as floating islands do). Graphs cached per cell
  (~1 ms per 1 km cell, guess). New noise fields are drawn last so existing seeds keep their terrain.

### Mouths
- Hillside entrance (most common): where a passage meets a slope over ~20 degrees it rises to daylight; roof at least
  3 m thick thinning into an overhanging lip, floor ramping to ground level, a talus fan below; opening 1.5-2x the
  passage width, wider than tall.
- Sinkhole or doline shaft (karst): a funnel with a vertical shaft or collapse pit, vertical walls 5-15 m, rubble cone.
- Skylight (lava tubes): a round collapsed-roof pit 5-15 m across every 200-500 m along a tube.
- Collapse gorge (karst only, rare): 50-200 m roofless stretch with broken sides, often ending at a natural bridge. The
  deliberate replacement for the old roof-collapse trenches (#549).
- Resurgence: a karst passage's lower end on a valley side, its stream from the existing spring sources.
- Away from entrances passages close 5 m under the surface. Mouths stay visible to ~8 m footprints; interiors fade.
- Later additions: collapse-pit sinkholes on flat ground, one near every spawn (#1181); mouth search tuned (#1115).

### Depth bands and connectors (#1465 web plan, #2070)
| Band | Depth | Content |
|---|---|---|
| Shallow | 25-250 m | today's networks, mouths, chambers; common metals in many small pockets; mild gas; no heat |
| Middle | 250-500 m | wider passages, more chambers, first ruins; mid-tier metals, fewer pockets, bigger deposits; heat gear 1 |
| Deep | 500 m to the mantle | large caverns, lava (after Plan 11), rare and radioactive ores in few big high-grade deposits; heat gear 2+, more gas, tougher creatures |
| Mantle | 1.5% of the radius under sea level (~900 m on Terra, deeper under mountains) | unmineable; caves stop 20 m above it |

- One depth table (#1952) holds band edges, pocket density and deposit size curves; anything keyed to it uses 250 m.
- The frozen-region limit (`frozenMax`) and crystal-pocket start (`crystalMin`) stay at 150 m (region thresholds).
- Bands are linked by descending passages, shafts and spiral ramps, walkable from a mouth to the deep band with the
  1.7 m capsule. Each band has its own network starts, radius range and region look.
- Region look and shape (option B): each underground region (`Underground_RegionAt`) gets its own tint, glow and
  decorations plus its own wall roughness and passage shape. Ice caves in the Frozen region (#2737).

### Environments (Plan 10)
- Water: generated static water stays out of caves. Cave water is finite fluid-sim water created within ~150 m of a cave
  site, asleep at equilibrium like ponds. Pools and sumps fill graph low points to their spill level (a 20 x 20 x 2 m
  lake is ~100k cells, guess). Karst underground rivers run from the sink or partway along to the resurgence; only
  stretches near the player are simulated. Cave carving must not breach water cells at generation (#1951).
- Formations: small ones (stalactites, stalagmites, soda straws, flowstone, rimstone) as instanced breakable decor in
  karst caves, deterministic from position, LMB gives calcite or limestone; columns and big stalagmites 1-3 m thick as
  terrain. Lava tubes get drips and ledges; fissures get chockstones.
- Materials: walls keep their stratum rock; new mud and clay on karst floors near water, calcite on formations, a dark
  glassy basalt lining in lava tubes; exposed ore a little more common on cave walls; some chambers hold geodes.
  Chunks hold at most 16 materials (`kPaletteSlots`): step 2 of the web plan widens this (#1466).
- Light: a twilight zone fades daylight over 20-40 m in from each opening; real darkness past it; sparse glow
  (glow-worms in wet karst, fungi near water); about +1 stop exposure underground. A pit or shaft open to the sky is
  lit from outside all the way down (#1067).
- Ambience: drips under stalactites, water sounds, echo when enclosed, draughts at mouths (Audio, #1242, #1294).

### Underground content (#1465)
- Metals at full GregTech scale plus 1-2 magic metals (meteoric iron; a mana-touched metal at mana nodes).
- Vein families (#1467): a main ore plus byproducts, placed by host rock, depth band and biome (shallow copper, tin,
  coal; middle iron, lead-zinc, nickel; deep chromite, tungsten, platinum group; near lava cinnabar, sulfur). A data
  file of families; the scanner names the family. Ore with depth: small pockets rarer deeper, deposits fewer, bigger
  and higher-grade, ore kinds per band. Indicator ores and a scanner density mode (#2063).
- Gems only from natural formations (#1474): geodes, pegmatite, kimberlite, corundum in marble, volcanic glass and
  peridot, crystal caves.
- Ruins in two eras: a lost colony (mineshafts, tech facilities) and an older native civilisation (temples, sanctums).
  Structure proposal (#1468, Terrain, 2026-11-30, not started): a second site layer per 256 m cave cell and band,
  anchored on a roomy passage, rooms as box carves saved as terrain edits (no new density segment kind), kinds as `.st`
  sets (mineshaft, bunker, crypt, sanctum), cache rolls by band, an exclusion zone per site, `/locate` support. Site
  chances (guess): 12% shallow, 8% middle, 5% deep per cell, x2 for mineshafts in ore cells.
- Caches (#2072): sealed containers rolled when opened from the opener's progress (parts, blueprints, alternate recipes
  per team, a research boost); open once per world (first team); opened by power, a specific part or a tool (later a
  key); 3 s hold. Power from a real grid, not the suit battery: 2000 / 20000 / 100000 EU at 8 / 32 / 128 EU/t. One small
  cache in most ruin sets, a vault in larger ones, deep vaults only underground.
- Hazards: gas pockets (methane explodes near flame, CO2 drains suit oxygen; reuse the dungeon gas vent, warn before
  harm), heat with depth, flooding through aquifer breaches. No cave-ins. Heat: cooling vest (T3) covers 250-500 m,
  thermal regulator (T5) 500 m on; one tier short fills a heat bar in 3 min then damages, two short in 30 s, HUD warns
  at half a bar; the bar cools twice as fast in a cooler band.
- Ruling 2026-12-11 (#3663, decisions.md "Tier gates: milestones from any track"): the deep band (500 m+) opens at T5,
  as above. The thermal regulator recipe (copper wire, 2 basic circuits, cloth) is craftable at T4 today; it moves to
  MV parts (#3789 (thermal regulator recipe is T4)). The phase II explore milestone "Below the heat line" moves to T5.
- Lava as a simulated fluid kind (slow, viscous, glowing, hot): lakes below a depth band, magma chambers under
  volcanoes; lava + water makes obsidian (#1469, after Plan 11). Volcano craters already have an Ash material and an
  emissive walkable-but-hot Lava crust (#1591).
- Drills (#2071): automated mining of large finite deposits; five drill tiers, 8 m head spacing, hard stop on depletion.
  The T3 machine is the "borehole rig" (LV version "LV borehole rig"); the contraption part is the "drill head", with a
  different name, look and recipe. Shaft-boring rigs and elevators come from rotation and Create-style contraptions.
- Creatures: cave species are leashed underground; only the Lost Miner wanders out near mouths at night (#1227). Cave
  creatures spawn only with a player underground, 24-64 m away, out of sight and in the dark (#1740); they read the
  region.

### Constraints and budgets
- `--test-terrain-gpu` exact every step; every addition a pure function of the seed, inside the `--cave-stats` hash,
  within the floating-rock budget (#1545, `caves/islands`), nothing new over the network (multiplayer: the host runs
  gas, heat and cache rolls; clients display).
- Performance: surface chunks no slower; target under +5% chunk build and spawn preload; a deep chunk may not build
  slower than a shallow cave chunk. Measured (#2070 step 7, seed 42, quiet -O3): a cave chunk 101 ms shallow L0, 63 ms
  shallow L2, 50-52 ms middle and deep; later deep L2 72-75 ms (likely a different chunk set, not filed).
- No erosion bake change, no bake version bump.
- Saves: new caves for everyone; each world records its generator version and old worlds keep their underground once
  versioned saves (#1693) land; save-breaking is fine until then. Cave water sites from an older version are dropped.

## Decisions
- Plan 10 (user, 2026-11-19, #615): (1) roof-collapse trenches replaced everywhere by designed entrances, collapse
  gorges with natural bridges in karst only (supersedes the #971 wet-lowlands rule); (2) new caves for all saves,
  `RAYLIBGAME_CAVES=0` keeps the old ones while the plan runs; (3) moderate abundance, an entrance every ~300-600 m on
  hilly and karst ground, few on plains, a New World "Caves" slider (0-2), background tunnels kept; (4) formations
  mixed: small ones breakable decor, columns and big stalagmites terrain; (5) real darkness past the twilight zone with
  sparse glow and about +1 stop underground, and a vertical pit or shaft open to the sky lit from outside all the way
  down; (6) simulated cave water made on approach, with #982 fixed first if column water becomes the default; (7) bats
  later.
- Underground plan (user, 2026-11-21, #1465): full GregTech metals plus 1-2 magic metals; real-ish geology with vein
  families; two eras of ruins; lava as a simulated fluid; gas pockets, heat with depth and flooding in; no cave-ins.
  Owners then: Lighting (caves, ores, gems), UI/UX (structures #1468 from 2026-11-22, hazards #1472), Water (lava,
  aquifers), Progression (metals). Later rulings moved generation to Terrain (web plan) and #1468 to Terrain
  (2026-11-30).
- 2026-11-27 (#1465): region look option B (looks and shape); caves reach the mantle; drills mine large finite deposits;
  rigs and elevators from contraptions; ore rarer but bigger and better with depth, kinds per band.
- 2026-11-27 evening: depth bands 25-250 / 250-500 / 500 m-mantle (replaced 150/500); heat starts at 250 m; heat gear
  and timers as above; `frozenMax` and `crystalMin` stay at 150 m; drill pools, yields, tiers, spacing and names
  confirmed; cache openers, 3 s hold, grid power amounts (confirmed 2026-11-28) and density confirmed; flare (#2062) and
  the tunnel lurker's dry-cave regions (#1740) confirmed; alternate recipes unlock per team.
- 2026-11-27 (#1468): ruins hold caches for now; ruined multiblocks only in ruined factories (surface or underground),
  later; ruin encounters option C: an own-creature exclusion zone now, set guards or bosses for the biggest sites later
  (after combat).
- Accepted defaults (web plan): the per-chunk budget, what makes deep hard (heat, gas, light, creatures; walking down
  is always possible, gear decides how long you stay), saves, multiplayer, purity rules as above.

## Build status and steps
Plan 10 (#615), behind `RAYLIBGAME_CAVES`:
1. Shared `caveDistance`, `--cave-stats`, `--test-caves` (#993, #994): closed.
2. Cave graph infrastructure, background tunnels redone (#995, #1021): closed.
3. Natural mouths, graph caves on by default (#1022, #1036): closed.
4. Karst river caves (#1052, #1056): closed.
5. Chambers replace noise caverns (#1058, #1061): closed.
6. Lava tubes (#1063, #1066): closed.
7. Fault fissures (#1076): open (a `RAYLIBGAME_CAVE_FISSURES` switch exists on staging). Ruled 2026-12-08: a small
   share are open-topped (GUESS 15%), dry ground only, in step 2. Native-era sites (#1468) are found by exploring only.
8. Cave water (pools, sumps, rivers): unknown; no step issue found. 9. Formations and materials: unknown.
10. Look and ambience: partly (shaft lighting #1067 closed; cave audio #1242 closed; sky light through mouths deferred
    to #1765). 11. New World "Caves" slider: unknown. 12. Bats: later. 13. Retire old caves: not done (switch remains).

Underground plan build order (web page) with state where known:
1. Confirm what the ladder already has; relabel #1466, #1467, #1543, #1547, #1553, #1565: unknown.
2. Material palette past 16 per chunk (#1466): open.
3. One depth table (#1952): open.
4. Islands gate scenario (#1545): open; #2025 (floating rock over budget) open and blocking #2070's acceptance.
5. Caves to the mantle (#2070): open, In review. Done: bands and deep caverns (#2503), every way in leads down
   (#2662), connectors (#2736, seed 42 walk reaches 931 m, 23.5 m above the mantle), ice caves (#2741), chunk build
   per band (#2739); shaft walk #2746 was ready on 2026-11-30. features.md: "step 4+" still open.
6. Region look and shape (#1465): Terrain plus Lighting; state unknown.
7. Creature spawns read the region (#1740) and the thrown flare (#2062): region spawns are in code
   (`Underground_RegionAt` in animals.cpp); flare state unknown.
8. Indicator ores and scanner density mode (#1467, #2063): open. Strata as a skewed bed sequence (#2064): open.
9. Gas pockets and heat (#1472): open. POI placement and exclusion zones (#1468): open, design proposed 2026-11-30.
10. Deep deposits and the drill (#2071): open. Ruin caches (#2072): open (`Caches_Roll` exists and takes a band, but
    `Cache_Open` passes band 0 per #1468).
11. Lava fluid (#1469) and aquifers and flooding (#1470): open, after Plan 11.
12. Shaft-boring rigs and elevators (#159, #1268-#1270): not checked.
Cave variety (#1471): open (ice caves done, sheet caves #1565 open).

## Open questions
- #1468: should native-era underground sites be findable only by exploring, or also hinted from the surface (a surface
  ruin whose dungeon continues down)? Recommendation: exploring only for now. Asked 2026-11-30; features.md lists
  "#1468 surface ruins" as waiting on Dewey.
- #1468 site chances and the first kinds (mineshaft, then bunker and crypt) are guesses awaiting a reply.
- Plan 10 steps 8-11 have no issues found; whether they are still planned as written or folded into #1465 is unclear.

## Not reached
- Research reports r-aef3ab5a, r-b8da521f and r-3407bb16 cited by the web plan: not read.

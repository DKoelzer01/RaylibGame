# Surface terrain: one model for cliffs, overhangs, rivers, lakes, ponds and waterfalls (#2516)

Read-only review of staging fbae6d31, 2026-11-29. Nothing was built, run or measured for this document. Shape
statements come from reading the code; numbers are quoted from the PRs, issues and code comments named beside them.
It builds on `build/waterfall-review-641.md` (the fall's shape, the references, the alcove proposal) and does not
repeat it. Values I propose are marked GUESS.

## Answer in short

- **Yes, a more comprehensive bake solves most of it, but not a finer height grid.** What is missing from the bake
  is *decisions*, not resolution: where each river runs after its meander, its water level at every node, where it
  falls and on which rock bed, how wide its valley floor is, where a cliff band crops out, where rock is undercut.
  Today those are decided after the bake, at world start or per sample, each by its own rule, on ground that a
  later rule then changes.
- The target is a **second bake stage on the river graph** (about 270k nodes, GUESS from #2415's 1.34 M samples at
  10 m), plus a sparse **feature list** (falls, pools, alcoves, shelters) and one **cliff-band field**. Seconds of
  bake time and a few MB, against 34-80 s and ~40 MB today. A 25 m planet grid would cost roughly 10x the bake
  (section 4) and is not needed.
- The one design rule that removes the patches: **the water level is decided once, and the ground near water is
  built from the level** (corridor profile + masked detail). Today the level is fitted to ground that six later
  rules then move.
- Option B (user, 2026-11-27) stays: 100 m coarse bake, chunk-time detail. This plan changes what the chunk-time
  layer is allowed to decide (nothing about levels), not where the relief comes from.
- First visible result: waterfalls (step 2), because a baked fall record makes the amphitheatre, pool and cap bed
  cheap. Then floating water (step 3), then lakes and ponds, cliffs, and true 3D alcoves.

## 1. Pipeline map today

R = 60 km (inferred: the 680 MB neighbour-table comment at erosion.cpp:1206 fits 6 x 1884^2 cells of 50 m).

| # | System | When | Reads | Writes | Where |
|---|---|---|---|---|---|
| 1 | Bake input: noise land + canyon notches, fault uplift, fold outcrops, karst, volcanoes, graded canyon floors | bake | seed, `gen`, strata | h0 per cell | voxel.cpp:482-520 (`tBakeInput`) |
| 2 | Strata column (province, beds, caprock by climate, biome multipliers) | bake + runtime | region noise, climate, pre-bake biome estimate | `StrataColumn` | strata.h:17-33, voxel.cpp:4541, 4599 |
| 3 | Coarse simulation, 100 m: implicit stream power by rock, glacial, creep, talus by hardness, wind | bake (100 steps of dt 4) | 1, 2 | `coarse`, `cut`, `heightScale` | erosion.cpp:242-561, 830-855 |
| 4 | Fine grid, 50 m: on B only the coarse result resampled (no simulation) | bake | 3 | `fine` | erosion.cpp:922-929 |
| 5 | Final routing, 50 m: flood, breach basins <= 8 m, B ponds, diagonal corners, classes, filled cells | bake | 4 | `flow`, `filled`, `pondList`, breach cuts into `fine` | erosion.cpp:1199-1383 |
| 6 | Pond thinning by biome | after the bake, before the cache | 5, climate | `pondList` | voxel.cpp:381-391 |
| 7 | Cache ERO9, shipped to joining clients | save / join | 3-6 | file, hash | erosion.cpp:1478-1560, hostserver.cpp:2195-2232 |
| 8 | River network: nodes, meander, discharge, widths, bank hold, falls, #631 passes, index | **every world start, every client** | 5 + *runtime* ground (`riverBankHeight`, `biomeShape`, `climateAt`) | `pieces`, `lakes` | rivers.cpp:619-1047, voxel.cpp:1004-1048 |
| 9 | `land()`: bake height + `TerrainBDetail` (gullies, fBm, masked by drainage) + `cliffFace` | per sample | 3, 4, 5 (`drainageAt`), 2 | `l.h`, `l.relief` | voxel.cpp:446-463, erosion.cpp:1785-1812 |
| 10 | `elevation()`: + detail noise, `biomeShape` (dunes, swamp pull-down), relief fade by rivers, `valleyCut`, `carve`, pond bowls and banks | per sample (per grid node) | 8, 9 | node height | voxel.cpp:778-874 |
| 11 | Water surface: lake level, river level, pond level | per sample | 8, ponds | `waterElevation` | voxel.cpp:908-928 |
| 12 | Density: height + crag noise + `rockFeature` (both masked by `riverChannel`) + caves + islands; `terrain3D` is off with the bake | per sample, CPU and GPU | 10 via the node grid, `Column3D` | density | voxel.cpp:2684-2706, 1195-1238 |
| 13 | GPU twin: `terrain.glsl`, `terrain_density.comp` | per block | node grid (h + `Column3D`), cave segments (binding 4) | density | architecture.md:5-9, 69-81 |

Dependency diagram (arrows = "is computed from"; `!` = a patch for a consequence of another box):

```
seed, gen ──> bake input (1) <── strata (2) <── climate, pre-bake biome
                 │
                 v
        coarse sim 100 m (3) ──> fine 50 m resample (4) ──> routing 50 m (5) ──> ponds (6) ──> cache (7) ──> MP client
                 │                                              │
                 │         ┌────────────────────────────────────┘
                 v         v
   land(): bake h + B detail (drainage mask) + cliffFace (9)
                 │
                 │      network build (8), per start, per client:
                 │        own level = routed ground + 0.8 incision
                 │      ! regionalShift: move levels with the swamp pull-down        (#903)
                 │      ! meander: move nodes up to 60 m off the routed cell         (#1988)
                 │      ! floorHalf: sample runtime ground to size the width         (#637)
                 │      ! bank hold: lower levels to 0.3 m under sampled banks, 3 m  (#640, #1520 perched)
                 │      ! fall placement by link slope on runtime ground             (#540, #625)
                 │      ! node pass: lower nodes onto ground another valley cut      (#631 / PR #2415)
                 │      ! falls placed again; lip pass moves lips upstream           (#631 / PR #2415)
                 │      ! backTop / backLip / backFalls for gorge heads              (#2419, #2441)
                 v                    │
   elevation() (10): h = land + detail + biomeShape
        ! relief fade within halfWidth+20..140 m of the nearest river   (voxel.cpp:796-798)
        - valleyCut for every piece within 175 m, deepest wins          (erosion.cpp:1834; level from valleyLevel)
        ! valleyLevel: extrapolation behind a link, lip floor, gorge heads up- and downstream (rivers.cpp:1098-1155)
        - carve: channel bed + 0.6 bank for 15 m                        (rivers.cpp:1170-1192)
        ! pond: level re-fitted to the sampled rim, rejects, 30 m bank on B (voxel.cpp:612-643, 852-860)
                 │
                 v
   density (12/13): ! riverChannel masks crag noise and rockFeature in channels (#1438); caves; (no overhang term)
```

The loop that causes most of the trouble: **(8) needs the final ground to set levels, and (10) needs the levels
to make the final ground.** It is broken today by building (8) on "the ground without rivers" and then patching:

- the meander moves a node off the cell whose ground gave it its level;
- `TerrainBDetail` is only partly masked on small streams (drainage 10^6 m^2 keeps ~74% of it, erosion.cpp:1792),
  so a 1 km^2 stream runs through gully relief that never heard of it; the bank hold then lowers the level;
- river A's `valleyCut` lowers the ground under tributary B after B's level was set: the node pass and lip pass;
- `valleyLevel`'s step at a lip is cut valley-wide: gorge heads, then the downstream bowl, which is the V of #641.

## 2. Overlaps and conflicts, by player-visible trouble

1. **Levels are set before the ground is final** (six `!` rules above).
   - #631 (thin streams show no water; disturbed water stands 1-2 m up; playtest 9, reopened 2026-11-29), #936
     (rivers still over 3 m above the ground in ~3% of samples), #264 (rivers fill terrain and form canals,
     playtest 6), #540 (walls of water down mountains).
   - After PR #2441: bed > 3 m over the ground 1.65% of samples near seed 42's start; planet-wide 16,323 of
     1.34 M (PR #2415). Each fix moved the number and created the next shape problem.
2. **A fall is a level step with no rock in it.** #633 (waterfalls cut massive V channels, playtest 9), #641
   (waterfalls: rock lip, plunge pool, graded bed), #625 (river heads start as a full-width waterfall).
   - Placement is by link slope > 0.4 (rivers.cpp:834); strata are not read; shape is `kHeadSlope` 1.0.
   - The bake does slow incision on hard beds (erosion.cpp:264), so knickpoints exist in the coarse profile, but
     smeared over 100 m cells, and nothing downstream knows which bed made them.
3. **Confluences and hanging tributaries.** #607 (tributaries meeting at different levels make waterfalls,
   playtest 8). Levels are `min` over children and never under the next lake (rivers.cpp:811-816), but the
   tributary's own ground is cut by the main stem's valley at runtime; the node pass repairs 1 node at a time.
4. **Still water has four makers.** Bake hollows on A (erosion.cpp:981), routing basins on B (erosion.cpp:1294-
   1325), noise ponds without a bake (voxel.cpp:720-746), and planned chunk-time lobed ponds (#1984 (small-pond
   feature)). Then `bakePond` re-fits each level to a sampled rim and rejects on six reasons (voxel.cpp:612-643).
   - #1965 (small ponds no longer generate), #2039 (option B bakes no ponds), "B lake shores" left open in PR
     #2007, #634 (river-bed materials on lake floors), #635 (jagged water edges at shores).
   - Lakes are the routing's filled cells; their floors get full `TerrainBDetail` wherever drainage is small,
     and nothing ties the detail's sign to the level.
5. **Cliffs: the same strata, three unconnected readers.** The bake's talus limit (erosion.cpp:489-493),
   `cliffFace` at runtime (voxel.cpp:4659-4680, from the 100 m gradient and the runtime height), materials.
   - #1963 (strata and karst steps read as man-made terraces, user 2026-11-27), #543 (stair-step terraces), #268
     (3D noise makes round bumps, not cliffs and overhangs, playtest 6).
   - `cliffFace` is faded out beside rivers with the gullies, so gorge and valley walls are the only steep ground
     with no beds. Falls sit exactly there.
6. **No overhangs at all, and the plan for them is a fourth reader.** `terrain3D` is off with the bake; #1231
   (the overhang field O per node) derives O from noise and biome rarity, not from where the bake left a hard bed
   over a soft one; its rule "O = 0 at rivers" excludes every fall and river-bend undercut in the references.
7. **Biome reshaping after the bake.** The swamp pull-down (up to 0.85 x the height, voxel.cpp:900-904) moves
   ground the routing already used; #903 patched levels with `regionalShift` (rivers.cpp:639).
8. **Four different "near water" masks.** `riverChannel` (halfWidth + 3..15 m, voxel.cpp:1200), the relief fade
   (+20..140 m), the drainage mask (log area 5.5-7.0), the wet cave roof (edge 60-120 m, voxel.cpp:1213). They
   disagree about where a river's influence ends, so detail returns at one distance and rocks at another.
9. **Multiplayer: the network is outside the shipped bake.** Each client rebuilds (8) from the bake plus its own
   float sampling of runtime ground (1.9 s on the user's PC, 7.2 s on the sandbox, PR #2415), unhashed.
   `EnvTune` statics shape valleys per machine (`RAYLIBGAME_B_VALLEY_W/_D`, `_B_MEANDER`, erosion.cpp:1820, 1842)
   and are in no key. I found no report of a host/client water mismatch; the exposure is structural.
10. **Dead paths that every fix must still A/B.** Option A's 50 m simulation (erosion.cpp:931-1018), the old
    200 m network (rivers.cpp:79-405), the non-bake-native branch of `elevation()` (voxel.cpp:809-841).

## 3. Target model: one causal chain

```
rock column (beds, hardness, joints)            strata.h, as today; one reader API
   -> uplift + base relief                      bake input, as today (+ the swamp floor moves here)
   -> Stage A: coarse landscape, 100 m          as today (stream power by rock, talus, creep, glacial, wind)
   -> Stage B: water solve on the river graph   NEW, in the bake
        B1 routing, breach, basins (50 m)         = routeFinal, kept
        B2 node positions (meander)               moved from the network build
        B3 lakes and ponds: fill, spill, sill     one rule; level stored once
        B4 long profile per river, by rock        graded reaches; knickpoints pinned on hard beds = falls
        B5 corridor per node                      floor half width, wall type, rim distance, valley depth
        B6 fall sites                             lip, top, base, cap bed [hb, ht], kind, pool radius/depth,
                                                  amphitheatre radius, gorge length
   -> Stage C: rock exposure                    NEW, in the bake
        C1 cliff-band field (50 m)                hard bed cropping out on a steep cell: bed range, face
                                                  normal, strength; on valley walls too
        C2 undercut records                       soft under hard at a fall, a river bend, a cliff foot,
                                                  the sea: alcove position, axis, width, depth, roof bed
   -> stored: grids + node table + feature list, one file, one hash, shipped to clients
   -> runtime, 2D (elevation, CPU):             corridor profile from B5/B6; cliff profile from C1;
                                                  detail x freeboard mask. Decides no level and no position.
   -> runtime, 3D (density, CPU = GPU):         alcove primitives from C2 on the cave-segment channel;
                                                  later the face-aligned term of #1232 fed by C1
```

**What lives where**

| Layer | Holds | Must not |
|---|---|---|
| Bake, grids | height 100 m, routing 50 m, cliff band 50 m, wetness | resolve anything under ~100 m as height |
| Bake, graph | node position, bed, water level, discharge width, corridor params; lake and pond levels | be recomputed on a client |
| Bake, features | fall sites, pools, alcoves, shelters, bend undercuts, sea notches | carry noise seeds only (store the numbers) |
| Runtime 2D | sub-cell shape: channel parabola, corridor cross-profile, cliff face / ledge / talus split, gullies and fBm outside corridors, dunes | change a level, move a lip, or lower ground under water it did not carve |
| Runtime 3D | alcoves, crag noise, tors and boulders, caves | create rock above air except through a stored record or the bounded face term |

**The freeboard rule (replaces the relief fade, the bank hold, the node pass and the pond re-fit).** For a sample
at distance `d` from a node's line with half width `w`, floor half width `f`, rim distance `r`:

- `d < w`: the channel bed (today's parabola, plus the pool bowl inside a fall site);
- `w <= d < f`: the valley floor at `level + 0.3..0.6`, no detail;
- `f <= d < r`: the stored wall profile from the floor up to the bake ground, detail amplitude ramping 0 -> 1;
- `d >= r`: bake ground + full detail.
- Lakes and ponds: inside the stored shore, ground <= level - depth profile; in a margin outside it, ground >=
  level + 0.3 rising to the bake ground. Detail is added after and clamped to the same side.
- Several corridors overlap: the lowest floor wins (as today), but the levels were solved with that in mind
  (B4 runs main stems first; a tributary's base level is the main stem's level at the junction).

**B4, the long profile.** Per river, upstream order, a 1D implicit stream-power pass (the same Braun-Willett step
as erosion.cpp:428) on the node chain resampled to ~10 m, with erodibility from `Strata_RockAt` at the bed's
height. Soft reaches grade smooth; a resistant bed holds a step. A step becomes a fall site when its drop passes
a threshold; its lip is the top of the bed, its base the grade below. That gives, by construction: monotone
levels, level-matched confluences (#607), hanging-valley falls only where a small stream cannot keep up with the
main stem, no falls at heads unless the rock steps there (#625), and falls on caprock ledges (every reference).

**Fall kinds from the same data** (the user's seven small-fall photos and waterfall1-8):

| Reference | Rock reading | Record |
|---|---|---|
| small 1, 2; smallwaterfall3 | one thin hard bed, jointed | drop 1.5-2 m, pool wider than the stream, no gorge |
| small 3, 7; waterfall5 (wide tiered curtain) | several hard beds in the drop | tiers; undercut ledges beside the sheet; wide shallow pool |
| small 4; waterfall1, 2, 4, 7 | thick cap over soft | plunge, amphitheatre, deep pool, walk-behind alcove |
| small 5, 6 | massive rock or boulder fill | cascade / slab slide, boulders in the channel, no gorge |
| waterfall3, 8 | fall at a canyon head | gorge wider than the river: cliff band over talus over a flat floor |
| waterfall6 (river-wide basalt steps) | a hard bed across a big river | lip as wide as the river, two tiers, no amphitheatre |

**Overhangs and alcoves (true 3D).** Two mechanisms, both fed by Stage C, neither by free noise:

- *Placed alcove* (first): a recess primitive on the cave-segment channel of `caveDistance`, which is already
  bit-exact on CPU and GPU (architecture.md:69). Roof plane = the base of the cap bed, floor = pool level + a
  ledge, depth from the soft bed's thickness and the drop (references: 10-20 m). One primitive serves fall
  alcoves, rock shelters under a cliff band, river-bend undercuts (overhang6) and sea caves.
- *Face-aligned term* of #1232 (Overhangs 2) for leaning and bulging faces and cap lips of a few metres, with its
  inputs `k`, normal and `[hb, ht]` read from C1 instead of #1231's noise field.
- Joints: a per-province joint spacing (2-6 m, GUESS) breaks C1's faces into blocks in the 2D cliff profile
  (small 2's "blocky stepped wall"); no density term needed.

## 4. Feasibility and cost

**Today** (sources beside each number)

| | Value | Source |
|---|---|---|
| Coarse grid | 942^2 x 6 = 5.3 M cells of 100 m | erosion.cpp:760 with R = 60 km |
| Routing grid | 1884^2 x 6 = 21.3 M cells of 50 m; stored fine grid 2012^2 x 6 = 24.3 M int16 (margin 64) | erosion.h:41-43 |
| Cold bake | 33.7-35.7 s (Windows, PR #2007); 80.1 s (sandbox, PR #2007); 134.7 s (sandbox, PR #2075) | PRs |
| A's 50 m simulation | + ~100 s on the sandbox (181.8 s against 80.1 s) | PR #2007 |
| Network build | 1.9 s (user's PC, -O3), 7.2 s (sandbox) every start | PR #2415 |
| Cache | ~40 MB deflated (42.7 MB in the task brief; not re-measured) from ~91 MB raw | hostserver.cpp:2197 |
| MP transfer | 8 MB/s default cap (`RAYLIBGAME_BAKE_KBPS`): ~5 s on a LAN; ~35 s at 10 Mbit/s up | hostserver.cpp:2198 |
| Rivers | 1.34 M samples at 10 m = ~13,400 km; ~5.0k falls a planet (seed 42) | PR #2415, #641 review |

**Stage B and C cost (all GUESS until measured in step 0/1)**

| Item | Size | Time |
|---|---|---|
| Node table: ~270k nodes x ~40 bytes | ~11 MB raw, 3-4 MB deflated | the network build's 2-7 s moves into the bake, once |
| Long profile: 1.34 M points x ~100 implicit steps | none stored beyond the node table | under 1 s |
| Fall sites, pools, alcoves, shelters: ~50k records x 48 bytes | 2.4 MB raw, ~1 MB | under 1 s |
| Cliff-band field: 21.3 M cells x 2 bytes, mostly zero | 43 MB raw, 1-2 MB deflated | one pass over the fine grid, ~1 s on 16 threads |
| **Total** | **+5-7 MB on ~40 MB (+15%)** | **+3-6 s bake; -2 to -7 s on every later start** |

**What a finer height bake would cost, and why it is not proposed**

- Whole planet at 25 m: 85 M cells, 4x the cells of A's 50 m pass and ~2x the steps: of the order of 800 s on the
  sandbox, a cache near 150 MB. Against the user's 2026-11-27 complaint that bake time costs hours a day (#1957).
- A 12.5 m raster only within 200 m of rivers: 13,400 km x 0.4 km / 156 m^2 = ~34 M cells, 69 MB raw (10-15 MB
  deflated), and a 2D simulation on a sparse band with its own boundary problems. The graph solve gets the same
  decisions for 1/100 of the cells, because the open problems are along-river (levels, steps, pools) and
  cross-section (floor, wall), not free 2D.
- Per-region on-demand bakes at runtime (a 2 km tile at 10 m = 40k cells): feasible for *hillslope* detail later
  (real gullies instead of the erosion-filter noise), never for levels: host and client would each compute tiles
  with no hash to compare, and tile borders need a fixed boundary. Keep it as a later option, outside this plan.

**Determinism**

- The bake uses `det::` libm and hashes the same on Windows and Linux at any thread count (#1905, #1967; PR
  #2007's hash 06282e2e6d6a761d on both). Stage B and C must follow the same rules: `det::` math, per-item results
  independent of the thread split, lists in cell or node order.
- Stage B samples the *bake's* ground (bilinear on the stored grids), not runtime noise. That removes the float
  noise path from level decisions. Runtime detail still has to match between host and client, as it does today
  (golden tests voxel.cpp:4715, 4806).
- Stored values are the host's bytes, so host/client agreement no longer depends on recomputation. Levels as
  int32 millimetres or raw floats (int16 at 0.1 m is too coarse for the 0.3 m bank margins).
- Tuning values (`EnvTune`) used by Stage B or by the runtime corridor go into `ErosionParamsKey` or into the
  file header, so two machines cannot shape the same world differently.
- Cache: ERO10; `kErosionBakeVersion` bumps at steps 1, 3, 4, 5, 6 and 7 below (reserve each in
  `tools/ci/protocol_reservations.txt`, decisions.md:393). To soften the rebake cost, version Stage B/C
  separately (GUESS: a second version number that only invalidates the tail of the file; Stage A's 30-80 s is
  kept and B/C re-run in a few seconds).

**CPU/GPU parity**

- Steps 0-6 change `elevation()` and the bake only. The GPU receives node heights; no GLSL change. Run
  `--test-terrain-gpu` anyway.
- Step 7 (alcoves) adds one segment kind to `caveDistance`, `terrain.glsl` and `terrain_density.comp`, inside the
  existing 6-vec4 segment record and the <= 32 segments a block budget. `caves/block-cost` and `caves/islands`
  (the floating-rock budget of #2431 (floating rock islands from the cave carve)) judge it.
- Step 8 (#1232) is the only one that grows the node upload (`Column3D` already holds `mask`, `f`, `wet`, `river`).

## 5. Staged migration

Every step: one PR into staging, an env switch for A/B, `tools/ci/prereview.sh`, `--test-terrain-gpu`, a note
that terrain near water moves in existing saves. One full regression after step 5 and one after step 7.

| # | Change | Switch | Judge | Retires | Risk |
|---|---|---|---|---|---|
| 0 | **Measure.** A scenario `world/surface-consistency` + a fixed capture set (three falls, two confluences, a lake shore, three ponds, a cliff, a valley wall). Metrics: bed over ground (exists), lake floor above level / shore below level, pond reject reasons, level steps at confluences, fall cross-sections (#641 review step 0), share of bake-steep hard cells with a face. A hash of the network's levels printed by host and client in `tools/test_join.sh`. | none | itself | the box-notch metric (it rewards a V) | none |
| 1 | **The network becomes part of the bake file.** Same code, run once after `routeFinal`, written as an ERO10 section, loaded on later starts and by clients. `EnvTune` values into the key. | `RAYLIBGAME_RIVERS_BAKED=0` | network hash identical to step 0; world start 2-7 s shorter; `test_join` hashes equal | per-start and per-client network build | low. `runoff` reads `gen.waterCycle` and climate: check they are in `landKey` |
| 2 | **Fall sites.** A stored record per fall: amphitheatre radius from the drop, cliff band over talus, flat floor, pool radius/depth, gorge length; cap bed read from strata at the lip (record only; levels unchanged). `valleyLevel`'s gorge heads call the site shape. Water gets `poolRadius`/`poolDepth` (ask Water first). | `RAYLIBGAME_FALL_SITE=0` | step 0 sections (floor width, V-ness, pool depth), captures beside the references, `water/river-on-ground` | `kHeadFlat`/`kHeadSlope` V, the downstream bowl of #2441, `carve`'s bank under gorge walls | low-medium: water surface width in pools (Water) |
| 3 | **Corridor-first ground (the freeboard rule).** Corridor params per node in the bake (floor, wall, rim; from discharge and rock); `elevation()` builds the ground from them and masks detail by corridor position. Levels come from the bake ground + corridor, not sampled runtime banks. The swamp floor moves into the bake input. | `RAYLIBGAME_RIVER_CORRIDOR=0` | bed > 3 m over ground 1.65% -> under 0.3% (GUESS); `--probe-water`; `water/river-dry`, `river-trench`, `river-bank-dig`; captures of small streams in gullied hills | relief fade (voxel.cpp:796-798), bank hold + perched rule (rivers.cpp:778-810), `floorHalf` sampling, `regionalShift`, the node pass (rivers.cpp:947-968), three of the four "near water" masks | medium: small streams get their own valley; the look of gullied slopes near streams changes |
| 4 | **Long profile by rock (B4).** Levels from the 1D solve; falls = steps on resistant beds; main stems first. Fall sites of step 2 are re-seated on the new lips. | `RAYLIBGAME_RIVER_PROFILE=0` | hanging 0, ledges 0, confluence steps over 0.5 m = 0, falls by kind and per km, `water/river-on-ground` planet-wide on seeds 42 and 2554 | slope-rule placement (rivers.cpp:834-840), falls placed again, lip pass (984-1004), `backTop`/`backLip`/`backFalls`, the upstream gorge head of #2419, `kFallMin` | medium-high: every level moves; Water's seeding and `--test-rivers` follow |
| 5 | **Still water as one rule (B3).** Lakes, ponds and plunge pools: stored level and shore, the freeboard rule on both sides, biome share applied in the bake. | `RAYLIBGAME_STILL_WATER=0` | `world/ponds` (>= 290 kept), pond rejects near 0, lake dry-floor and drowned-shore samples, shore captures | `bakePond`'s rim re-fit and rejects, the B pond bank (#2039), `keepPonds` after the bake, the no-bake noise ponds; #1984 becomes a pond *shape* on a stored site | medium: Water's `claimPond` and lake ids must keep working |
| 6 | **Cliff-band field (C1).** The bake marks hard beds cropping out on steep cells and on corridor walls (bed range, normal, strength). `cliffFace` and the corridor wall profile read it; joints break faces into blocks. | `RAYLIBGAME_CLIFF_FIELD=0` | #1882 cliff-run length and step-height histogram; captures of a mesa, a karst wall, a gorge wall; #1963's terrace complaint | `cliffFace`'s own gradient/bed logic and its fade at rivers; #1231's noise-driven O (the field is O) | low-medium |
| 7 | **Alcove primitive (C2), falls first.** A cave-segment kind: recess under a roof plane. Placed from fall sites (walk-behind), then shelters under cliff bands, bend undercuts, sea notches. | `RAYLIBGAME_ALCOVES=0` | `--test-terrain-gpu` exact, `caves/islands`, `caves/block-cost`, a new `--test-overhang-solid`, captures beside waterfall2/4/7 and overhang2/3/6 | #1235's separate sea-notch mechanism; the "O = 0 at rivers" rule | medium: parity, segment budget, plants and loose stones in recesses, the sheet clearing the wall (Water) |
| 8 | **Face-aligned term** (#1232), fed by C1, for leaning and bulging faces. | `RAYLIBGAME_OVERHANGS` | #1232's own tests, frame time in a quiet slot | `terrain3D` and its `Column3D::mask/f` | high: node upload grows, three shader sites |
| 9 | **Delete option A and the old paths** once B is confirmed final; optionally rebuild the B fine grid at load instead of storing it (it is the coarse grid resampled plus breach cuts and sea input: ~80% of the cache's values). | none | bake hash unchanged; cache size; load time | erosion.cpp:931-1018, rivers.cpp:79-405, voxel.cpp:809-841, the no-bake `elevation` branch for planets | low, but irreversible: user's OK |

Order notes: step 1 is invisible but makes every later step a stored record instead of a per-start rule. Step 2
is the first thing the user sees and is what they asked for today. Steps 3 and 4 are the #631 fix proper. Step 2
survives step 4 unchanged (only where lips sit moves).

## 6. What to keep, what to delete

**Keep as is**

- Stage A: the coarse simulation, its rock coupling, hillslope 15, coarse dt 4, biome multipliers (#1990).
- Strata (strata.h) as the single rock source. Add one call that returns the bed sequence across a height range
  (falls and cliff bands need "hard over soft between h1 and h2"); do not add a second rock model.
- `routeFinal`: flood, the 8 m cumulative breach, pond basins, diagonal corners.
- The meander field and `valleyCut`'s noise-varied width, depth and profile (they become corridor params).
- `TerrainBDetail` and the detail noise, outside corridors. `carve`'s channel parabola.
- `caveDistance` and its GLSL twin; `rockFeature`. Boulders are wanted *in* channels below falls (small 5, 6, 7):
  the #1438 mask should become "no boulders in the wetted channel except in a fall's apron" (ask Water).
- The cache's piece format, hash and the #998 download.

**Delete (at the step named)**

- Step 2: gorge heads' V and bowl. Step 3: relief fade, bank hold, perched rule, `floorHalf`, `regionalShift`,
  node pass. Step 4: slope-rule falls, lip pass, `back*` fields, `kFallMin`. Step 5: `bakePond`'s re-fit,
  `keepPonds`, the B pond bank, noise ponds. Step 6: `cliffFace`'s own logic. Step 8: `terrain3D`.
  Step 9: option A, the old network, the non-bake-native river branch.
- Issues this plan would close or absorb: #640 (grade rivers on the final ground: it is step 4, moved into the
  bake), #936, #607's remainder, #1231 (absorbed by step 6), #1984 (reduced to shapes), #268 (by steps 6-8).

## 7. Rulings that bear on this, and where the plan departs

| Ruling | Source | Plan |
|---|---|---|
| "Terrain v2 is option B ... 100 m bake, dt 4, valleys 15-60 m, half-width 40 m plus 4x for rivers, breach <= 8 m" | decisions.md:344-346 (user, 2026-11-27) | kept; the values become stored corridor params |
| "Hillslope about 15" (keep the gullies and sharper crests) | decisions.md:343; erosion.h:52-53 (user, 2026-11-26) | kept |
| "Bake <-> biome coupling is in scope" | decisions.md:347 | used: the swamp floor and pond shares move into the bake |
| "Ponds on B come from the 50 m routing ... the coordinator's default ... revertible" | decisions.md:348 (2026-11-27) | kept as the basin source in step 5 |
| "Lakes = whole filled basins ... level held 3 m under the land sampled around them; ... a capped (4 m) bank" | decisions.md:48-50 | **departs**: superseded in code already (bake-native lakes take the flood's level, no bank); step 5 makes that the stated rule. Needs a line in decisions.md |
| "Sea, rivers and large lakes (> ~1 km^2) are infinite; rivers can be diverted; small lakes/ponds are finite once disturbed" | decisions.md:107-108 | kept; plunge pools count as river water |
| Dry river channels: "fade detail and rock features inside channels ... wider rivers sized to their valleys + a water-cycle slider" | decisions.md:152-153 (2026-11-22) | **departs in one place**: boulders in a fall's apron and cascade reaches (decision 4 below) |
| "steep terrain comes from formations in the bake input, not post-bake steps" (Plan 9) | architecture.md:9 | consistent: cliffs and falls move toward the bake |
| "a dry river bed is a bug" | architecture.md:49-50 | kept; step 3's metric |
| The host ships its bake; clients cache it by hash | #998 (user, 2026-11-19); #351 item 4 | extended to the network and features |
| Overhangs wanted; earlier cliffs and overhangs "well below the user's standards"; study rule O = 0 at rivers | #999 (user, 2026-11-19/20) | **departs**: overhangs sit at falls and river bends (decision 3) |
| "the continuation of the river should start at the terrain level below the waterfall" | #540 (user, 2026-11-15) | kept: a fall's base is the graded level below |
| Rivers joining "eroded the terrain over time to form a proper junction" | #607 (user, 2026-11-16) | step 4 |
| "most rivers 10-20 m wide, the big ones ... 30-50 m" | rivers.cpp:716 (#637, user) | kept |
| "option a, valleys that meander" | erosion.cpp:1815 (user, 2026-11-27) | kept; positions stored |

The earlier review said "Not proposed: another bake change" because a 100 m grid cannot hold a lip. This plan
agrees about the grid and disagrees about the conclusion: the lip goes into the bake as a record, not as cells.

## 8. Decisions needed from the user

1. **Bake the river graph and features (Stage B/C), or keep fitting at runtime?** Recommendation: bake them.
   Cost +3-6 s and +5-7 MB (GUESS); it is what makes levels final and puts them under the multiplayer hash.
2. **Order: waterfalls first (step 2) before the floating-water fix proper (steps 3-4)?** Recommendation: yes.
   Step 2 is the visible result and survives the later steps.
3. **Overhangs at water.** The study's rule keeps overhangs away from rivers. The references put them at falls,
   river bends and the sea. Recommendation: reverse the rule for placed alcoves; keep it for the face term.
4. **Boulders and rock in channels below falls** (small 5, 6, 7), against the 2026-11-22 ruling to keep rock
   features out of channels. Recommendation: allow them in a fall's apron and in cascade reaches only, after
   Water confirms the water still reads as flowing.
5. **Fall kinds follow the rock** (plunge, tiers, cascade, slide), so tall plunges with walk-behind alcoves are
   landmarks and most falls are 1.5-5 m ledges. Recommendation: yes; it is what the seven new photos show.
6. **Small streams get their own small valley** (step 3) instead of running across gully relief.
   Recommendation: yes, with rim widths from 15 m at a head (GUESS), judged on captures.
7. **Swamps flattened in the bake input** instead of after the bake. Recommendation: yes; rivers then route on
   the ground they will run on. Swamp edges will look different (wider, drained by real channels).
8. **Bake versions.** Six bumps over the plan, each a rebake everywhere. Recommendation: a separate version for
   Stage B/C so only the cheap tail re-runs; batch steps 3+4 into one bump if they are ready together.
9. **Delete option A and the old river paths (step 9).** Irreversible. Recommendation: after one playtest of
   step 5, yes.
10. **Record the 2026-11-19/20 overhang rulings and the bake-native lake rule in decisions.md.** They live only in
    #999 and in code today. Recommendation: yes (the coordinator writes them).

## 9. Not checked

- The cache size (42.7 MB) and the planet radius are from the brief and from code comments, not measured.
- Node and feature counts, Stage B/C times and sizes are estimates; step 0 and step 1 measure them.
- Whether `gen.waterCycle` and every climate input of `runoff` are covered by `landKey` (step 1's first check).
- `terrain.glsl`'s current node layout and the free segment kinds were not read line by line; step 7 starts there.
- The Overhangs study artifact was taken from the #641 review's summary, not re-read.
- Plan 10's document (W1-W3) was read only through its issues #639, #640 and #641.
- Section 10's citations are from memory. No paper was opened or searched for in this session: check author, year
  and claim before quoting one outside this file.

## 10. Prior art, what to adopt, and a research track (user, 2026-11-29)

The user: "I am not opposed to finding novel solutions to this problem; If there are not academic papers or
industry standards we could leverage, I am open to a long term investigation and development of our own solution."

Short answer: **most of Stage B has published methods we can adopt almost directly; Stage C has partial
precedent; nothing published does the whole chain** (planet scale, deterministic for multiplayer, real-time 3D
overhangs that follow from the erosion). The in-house part is the link between them, and one open question
(cliff and undercut retreat) that is worth a research track.

### 10.1 What exists

| Topic | Work (from memory) | What it gives | Fit |
|---|---|---|---|
| Stream power, implicit, O(n) | Braun and Willett 2013; Cordonnier et al. 2016 (terrain from uplift and fluvial erosion) | our Stage A already | in use |
| Faster / analytical stream power | Schott et al. 2023 (interactive erosion authoring, GPU); Tzathas et al. 2024 (analytical erosion) | a route to a cheaper or finer Stage A later | optional; GPU floats break the cross-platform hash unless used for preview only |
| Depressions: fill, spill, lake graph | Barnes et al. 2014 (priority-flood); Cordonnier, Bovy and Braun 2019 (linear flow routing through depressions); Barnes et al. 2020 (Fill-Spill-Merge) | lakes as a graph of basins with sills and spill order; water volume decides full or partly full | **adopt** for B3: `routeFinal` is already a priority flood; add the basin graph and sill records |
| Knickpoints and retreat | Whipple and Tucker 1999 (stream-power wave); Berlin and Anderson 2007 (retreat speed proportional to area^m, Roan Plateau); Crosby and Whipple 2006 (236 knickpoints, most near a threshold area on tributaries) | where falls end up: main stems retreat fast, falls stall on small tributaries at ~10^5-10^6 m^2 | **adopt** for B4: the 1D profile solve and the "falls sit on tributaries" statistic as a check |
| Waterfalls with caprock | Haviv et al. 2010 (vertical knickpoints with resistant caprock); Lamb and Dietrich 2009 (toppling in jointed rock); Gilbert 1907 (Niagara) | a fall keeps a vertical face only while a strong bed sits over a weak one; face height = cap + undercut weak bed; jointed rock gives blocky steps | **adopt** as B6's rule table (fall kind from the bed sequence and joint spacing) |
| Plunge pools | Scheingross and Lamb 2017 (plunge-pool erosion model) | pool depth and radius from drop height and discharge | **adopt** as a scaling law for pool size (replace my GUESS numbers) |
| Layered rock in landscape models | Forte, Yanites and Whipple 2016; Perne et al. 2017; Landlab's lithology component | contrasts in erodibility make benches, cliffs and moving knickpoints; dip matters | confirms Stage A's coupling; nothing to add at 100 m |
| Caprock cliffs and escarpment retreat | Ward, Berlin and Anderson 2011; Glade, Anderson and Tucker 2017 (blocks armour the slope below a cap); Duszynski et al. 2019 (review) | cliff band over a block-covered talus slope; retreat rate set by the weak layer and block size | **adopt the profile** (cliff / talus / pediment proportions) for C1; the retreat process itself is research (R1) |
| Rivers first, terrain after | Genevaux et al. 2013 (terrain from hydrology); Peytavie et al. 2019 (procedural riverscapes: channel types and features from slope and flow) | river graph as the primary structure; reach classification (pool, riffle, cascade, fall) | **adopt** the reach classification for corridor params (B5) |
| Waterfalls in graphics | Emilien et al. 2015 (coherent waterfall scenes) | terrain fitted to a waterfall network: lips, contact points, pools | closest to step 2; it is author-driven, ours is rock-driven. Borrow the terrain-fitting constraints |
| Meanders | Howard and Knutson 1984; Paris et al. 2023 (authoring and simulating meandering rivers) | curvature-driven migration, cut-offs, oxbows | later option for B2; today's noise meander is enough |
| Material stacks with overhangs | Peytavie et al. 2009 (Arches: stacks of rock, sand, air, water per column) | 2.5D columns that hold overhangs, arches, caves; stabilisation of loose material | the model for C2's records; their solver is interactive and local, not planet scale |
| 3D features on a height field | Paris et al. 2019 (terrain amplification with implicit 3D features); Paris et al. 2021 (cave networks) | overhangs, arches and caves as implicit primitives placed from geology rules on a height field | **the closest published match to steps 7-8**; adopt the primitive set and the placement-by-rock idea |
| Weathering of rock faces | Beardall et al. 2007 and Jones et al. 2010 (spheroidal and cavernous weathering by curvature) | hollows grow where rock is concave and weak; hoodoos, alcoves, tafoni | input for R2; voxel simulations, offline |
| Overhangs by warping | Gamito and Musgrave 2001 | displace a height field sideways | not recommended: no link to rock, and it is what #268's bumps look like |
| Review | Galin et al. 2019 (review of digital terrain modelling) | the map of the field | reading list |

Industry practice:

- **Offline tools** (Houdini height fields, Gaea, World Machine, World Creator): layered height fields (bedrock,
  sediment, debris), hydraulic and thermal erosion, strata and terrace filters. No overhangs; rivers are splines
  carved afterwards; waterfalls are placed by artists.
- **Shipped open worlds** (Horizon Zero Dawn, Far Cry 5, Ghost Recon Wildlands: all published Houdini
  pipelines): eroded height field + rule-placed cliff and rock meshes + spline rivers. Overhangs and waterfalls
  are meshes, hand placed or rule placed. This is the industry standard and it does not transfer: our terrain is
  diggable voxels, generated at run time, on a planet.
- **Voxel games**: Minecraft 1.18+ uses 3D density noise shaped by splines (overhangs from noise, unrelated to
  rock or water) and "aquifers" (a local water level per region, so water can stand at different heights
  underground). No Man's Sky: 3D noise. Neither derives a fall or an overhang from erosion. The aquifer idea is
  the same as our stored basin levels.
- **Simulation codes** (Landlab, FastScape, CHILD): reference implementations for B3/B4 to compare against, not
  libraries to embed (Python or Fortran; not deterministic across platforms the way our `det::` math is).

### 10.2 Adopt directly (no research needed)

| For | Method | Step |
|---|---|---|
| Lake and pond levels, spill order | basin graph on the priority flood (Cordonnier 2019 / Fill-Spill-Merge) | 5 |
| River long profile and fall positions | 1D implicit stream power per river with per-node erodibility; knickpoint statistics as the check | 4 |
| Fall kind, face height, tiers | caprock rule table (Haviv 2010, Lamb and Dietrich 2009) | 2, 4 |
| Pool radius and depth | plunge-pool scaling (Scheingross and Lamb 2017) | 2 |
| Reach types and corridor params | riverscape classification (Peytavie 2019) | 3 |
| Cliff band / talus / pediment profile | caprock hillslope form (Ward 2011, Glade 2017) | 6 |
| Alcove, overhang and arch primitives | implicit features placed by rock (Paris 2019), on our cave-segment channel | 7, 8 |

### 10.3 Where nothing fits

1. **Cliff and escarpment retreat in plan view.** Why canyons are wider than their rivers, why fall heads are
   amphitheatres, why mesas and buttes stand off a plateau. The 1D papers give the profile; no graphics paper I
   know gives the plan shape from the rock at a cost we can pay. Step 2 fakes it with a radius from the drop.
2. **Undercut depth from process.** How deep an alcove is, and where shelters form away from water. Weathering
   papers simulate it on voxels offline; nobody stores the result as sparse records.
3. **The whole chain under our constraints**: one planet, one hash, records evaluated bit-exact on CPU and GPU.
   This is integration, not science; the staged migration covers it.

### 10.4 Research track (beside the migration, never blocking it)

Each item is a bake-side experiment behind an env switch, judged on captures beside the references and on the
step 0 metrics. An item that fails its kill criterion is dropped and the migration's simpler rule stays.

| # | Question | Experiment | Milestone | Kill criterion |
|---|---|---|---|---|
| R1 | Can the bake compute cliff retreat as a front? | After Stage B: start fronts at fall lips and incised valley walls where a cap bed is exposed; move them outward on the 50 m grid at a speed from the weak bed's erodibility, the cap's thickness and drainage (a fast-marching pass, det math). Store "distance behind the cliff line" and the line's height per cell. | M1 (S): amphitheatre width at 20 falls against the references' 5-15x stream width. M2 (M): canyons, mesas and buttes on one sedimentary province, captures. M3: replaces step 2's radius rule and feeds C1. | after M2: no visible gain over step 6 on captures the user judges; or over +5 s bake; or cliff lines need under-50 m detail the grid cannot hold |
| R2 | Can undercut depth come from a weathering rule instead of a table? | At each C2 site, a 2D cross-section solve (height x depth into the wall, ~0.5 m cells, a few hundred cells) with curvature and moisture driven retreat of the weak bed (after Jones 2010), until the roof's span limit for the cap rock. Output: depth, roof profile, 3-5 numbers a record. | M1 (S): 50 sections, depth histogram against the references' 10-20 m at falls. M2 (M): records feed step 7's alcove. | spread of depths no better than a table by drop and bed thickness; or over 2 s for the planet's ~50k sites |
| R3 | Is a local fine erosion pass worth it for hillslopes? | Fixed 2 km tiles at 10 m in the bake for a sample of regions (not at run time): real gullies and fans instead of `TerrainBDetail`'s filter noise, with corridor levels as fixed boundaries. Measure cost a tile and compare captures. | M1 (M): 10 tiles, cost and captures. M2: decide between planet-wide (about 4,500 tiles a face-equivalent: only if under 20 ms a tile), landmark regions only, or never. | over 20 ms a tile at -O3 (GUESS threshold: 6 minutes a planet beyond that); or visible seams at tile borders |
| R4 | Do material stacks (Arches) pay for themselves? | Paper study only: what a per-column stack (rock / air / rock) would cost in the node grid and both shaders, against sparse records. | a one-page comparison after step 7 ships | default: not pursued unless step 7's records hit the 32-segment budget in real scenes |

Order and cost: R1 first (it improves the feature the user asked about and reuses Stage B). R2 only after step 7
exists to show it. R3 is independent and can go to a subagent with the sandbox. Budget GUESS: R1 two sessions,
R2 one, R3 two; none starts before step 4 has merged, because all three need final levels.

Decision 11 (added to section 8): **run the research track beside the migration, with these kill criteria?**
Recommendation: yes for R1 after step 4; R2 and R3 only on the user's go after seeing step 7 and step 6.

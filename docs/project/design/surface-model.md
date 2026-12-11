# Surface model: one cohesive model for cliffs, rivers, lakes and falls

State: Building (features.md, 2026-12-08). Area: terrain.
Flag: none for the feature; one A/B switch per step (below). Tracking: #2516 (surface model plan), #2522 (step 0,
measure), #2523 (step 1, network in the bake), #641 (step 2, waterfalls), #2524 (step 3, corridors), #2525 (step 4,
long profile), #2526 (step 5, still water), #2527 (step 6, cliff-band field), #2528 (step 7, alcoves), #1232 (step 8,
face term), #2529 (step 9, delete option A), #2530-#2532 (research R1-R3).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- #2516 (surface model plan) issue body and comments: the review (sections 1-9), section 10 (prior art and research
  track), the user's approval and the overhang ruling (all 2026-11-29)
- #2525 (long profile), #2526 (still water), #2527 (cliff-band field), #2528 (alcoves), #2529 (delete option A) issue
  bodies and latest comments
- docs/notes/decisions.md, "Surface terrain: one cohesive model" and "Earlier rulings behind #2516"
- code_grep on staging (770d59b8) for the step switches

## What it is
Surface features (cliffs, overhangs, rivers, lakes, ponds, waterfalls, gorges, strata) were made by separate passes,
each patching the result of another: the river network set water levels from runtime ground that later rules then
moved. The plan makes them one causal chain: rock column, then the erosion bake (Stage A), then a water solve on the
river graph (Stage B) and a rock-exposure stage (Stage C), all stored in the bake file and shipped to multiplayer
clients. At runtime the 2D and 3D layers only shape what the bake decided; they decide no level and no position.

## Design

### The core rule
The water level is decided once, in the bake, and the ground near water is built from the level (a corridor profile
plus masked detail). Option B (100 m coarse bake, chunk-time detail; see biome-variants.md) stays.

### Target chain
1. Rock column (strata.h, one reader API; add a call that returns the bed sequence across a height range).
2. Uplift and base relief in the bake input (the swamp floor moves here).
3. Stage A: coarse landscape at 100 m, as today (stream power by rock, talus, creep, glacial, wind).
4. Stage B, water solve on the river graph (about 270k nodes, guess):
   - B1 routing, breach (<= 8 m cumulative), basins at 50 m (`routeFinal`, kept).
   - B2 node positions (meander), moved from the per-start network build.
   - B3 lakes and ponds: fill, spill, sill as one rule; level stored once (basin graph on the priority flood).
   - B4 long profile per river: a 1D implicit stream-power pass on the node chain resampled to ~10 m, erodibility from
     `Strata_RockAt` at the bed height; main stems first; a tributary's base level is the main stem's level at the
     junction. A step on a resistant bed becomes a fall site when its drop passes a threshold.
   - B5 corridor per node: floor half width, wall type, rim distance, valley depth (reach classification).
   - B6 fall sites: lip, top, base, cap bed range, kind, pool radius and depth, amphitheatre radius, gorge length.
5. Stage C, rock exposure: C1 cliff-band field at 50 m (hard bed cropping out on a steep cell or a corridor wall: bed
   range, face normal, strength); C2 undercut records (soft under hard at a fall, a river bend, a cliff foot, the sea:
   position, axis, width, depth, roof bed).
6. Stored: grids, node table and feature list in one file, one hash, shipped to clients.
7. Runtime 2D (`elevation()`, CPU): corridor profile from B5/B6, cliff profile from C1, detail times freeboard mask.
8. Runtime 3D (density, CPU = GPU): alcove primitives from C2 on the cave-segment channel; later the face-aligned term
   of #1232 fed by C1.

| Layer | Holds | Must not |
|---|---|---|
| Bake, grids | height 100 m, routing 50 m, cliff band 50 m, wetness | resolve anything under ~100 m as height |
| Bake, graph | node position, bed, water level, discharge width, corridor params; lake and pond levels | be recomputed on a client |
| Bake, features | fall sites, pools, alcoves, shelters, bend undercuts, sea notches | carry noise seeds only (store numbers) |
| Runtime 2D | channel parabola, corridor cross-profile, cliff face / ledge / talus, gullies and fBm outside corridors, dunes | change a level, move a lip, lower ground under water it did not carve |
| Runtime 3D | alcoves, crag noise, tors and boulders, caves | make rock over air except by a stored record or the bounded face term |

### Freeboard rule
For a sample at distance d from a node's line, with half width w, floor half width f and rim distance r:
- d < w: channel bed (the parabola, plus the pool bowl inside a fall site);
- w <= d < f: valley floor at level + 0.3..0.6 m, no detail;
- f <= d < r: the stored wall profile from floor to bake ground, detail ramping 0 to 1;
- d >= r: bake ground plus full detail.
- Lakes and ponds: inside the stored shore, ground <= level - depth profile; in a margin outside, ground >= level + 0.3
  rising to the bake ground. Detail is added after and clamped to the same side.
- Overlapping corridors: the lowest floor wins; levels were solved with that in mind.

### Fall kinds follow the rock
| Rock | Fall |
|---|---|
| one thin hard bed, jointed | drop 1.5-2 m, pool wider than the stream, no gorge |
| several hard beds in the drop | tiers, undercut ledges beside the sheet, wide shallow pool |
| thick cap over soft | plunge, amphitheatre, deep pool, walk-behind alcove |
| massive rock or boulder fill | cascade or slab slide, boulders in the channel, no gorge |
| fall at a canyon head | gorge wider than the river: cliff band over talus over a flat floor |
| a hard bed across a big river | lip as wide as the river, two tiers, no amphitheatre |

Most falls are 1.5-5 m ledges; tall plunges with walk-behind alcoves are landmarks. Pool size from plunge-pool scaling
(Scheingross and Lamb 2017) in place of guessed numbers. Joints: per-province spacing 2-6 m (guess) breaks C1 faces
into blocks in the 2D cliff profile.

### Overhangs and alcoves
- Placed alcove: a recess primitive on the cave-segment channel of `caveDistance` (already bit-exact CPU/GPU). Roof
  plane at the cap bed's base, floor at pool level plus a ledge, depth from the soft bed's thickness and the drop
  (10-20 m in the references). One primitive serves fall alcoves, rock shelters, bend undercuts and sea caves. Must fit
  the 6-vec4 segment record and the <= 32 segments a block budget.
- Face-aligned term (#1232): leaning and bulging faces, cap lips of a few metres, inputs read from C1.
- Noise-driven overhangs stay as well (see Decisions); overhangs.md has the noise field.

### Ponds as one rule (step 5b, as built)
A pond's shore is 16 radii fitted once from the bake's ground (derived from the bake bytes, not stored: no bake bump).
The level is the bake's, bounded by the lowest bake ground on the ring at the shore cap + 1.0 m (guess). No runtime
re-fit; bowl depth is no longer a reject (lake, lake-bank and river overlap rules stay). Inside the shore the detail
is cleared with a bowl under the level; outside, a bank 0.3 m over the level fades to the ground over 12 m: the second
place water raises ground (after the river freeboard). Water's edge tests use `pondShore(p, dir) * 1.05`. Ponds rose
169 to 260 on seed 42 and 154 to 232 on seed 2554. `RAYLIBGAME_STILL_WATER=0` runs the old rule. Water's `claimPond`
and lake ids keep their schemes (PondId of the 260 m cell; network lake ids).

### Cost and determinism (estimates from the review, guesses until step 0/1 measure them)
- Stage B/C: +5-7 MB on ~40 MB cache (+15%), +3-6 s bake, and 2-7 s saved on every later start (the network build
  moves into the bake). A 25 m planet bake was rejected (~10x the bake, cache near 150 MB).
- `det::` math, per-item results independent of thread count, lists in cell or node order. Stage B samples the bake's
  ground, not runtime noise. Levels as int32 millimetres or raw floats (int16 at 0.1 m is too coarse). Tuning values
  (`EnvTune`) go into `ErosionParamsKey` or the file header. Cache ERO10.
- Steps 0-6 change only `elevation()` and the bake (no GLSL change); step 7 adds one segment kind in the CPU and both
  shaders; step 8 grows the node upload.

### Research track (beside the migration, never blocking it)
- R1 (#2530): cliff retreat as a front-propagation pass in the bake (amphitheatres, canyons wider than rivers, mesas).
  Kill: no visible gain over step 6, over +5 s bake, or needs detail under 50 m.
- R2 (#2531): undercut depth from a cross-section weathering solve per alcove site. Kill: no better than a table, or
  over 2 s for ~50k sites.
- R3 (#2532): 10 m erosion tiles in the bake for hillslopes, sample regions first. Kill: over 20 ms a tile, or seams.
- R4: material stacks (Arches), paper study only after step 7.

## Decisions
- 2026-11-29 (#2516, user): "Yes, the research track and surface terrain plan can go ahead as planned." Decisions 1-11
  of the review as recommended: bake the river graph and features (Stage B/C); waterfalls (step 2) first; reverse the
  no-overhangs-at-rivers rule for placed alcoves only (keep it for the face term); fall kinds follow the rock; small
  streams get their own valley (rim widths from 15 m at a head, guess); swamps flattened in the bake input; a separate
  Stage B/C bake version; research R1 after step 4, R2 and R3 on the user's go after steps 7 and 6.
- 2026-11-29, later the same day (#2516 comment, answering the conflict with the 2026-11-19 overhang ruling): "For the
  cliff and overhang research, both should exist if needed. Go with the plan we just made for now, and if overhangs
  still aren't generating as I would like, we can place them as features later." Steps 6 and 7 go ahead and
  noise-driven overhangs stay (#1232 fed by the cliff band). This amends the 2026-11-19 "noise field, not placed
  features" ruling. decisions.md still says this answer is not recorded; it is recorded on #2516.
- Still gated: step 9 (#2529, delete option A) is irreversible; ask again after a step-5 playtest. Boulders in fall
  aprons and cascade reaches wait for Water to confirm (they depart from the 2026-11-22 rule keeping rock features out
  of channels).
- Below a fall the rock decides (user, 2026-11-29, #641): a plunge pool at the base, then banks that vary along the
  river (a cliff where a hard bed crops out, talus or a gentle bank in soft rock), no fixed cross-section; width and
  wall angle change along the river. The even 1 m/m gorge slopes of #2441 read as a man-made V.
- Lakes are bake-native (#547): a lake is a filled basin of the flood deeper than `lakeDepth`, its level the basin's
  highest filled height, no held-under rule and no bank. This replaced the older "held 3 m under the land, capped 4 m
  bank" rule.
- Ponds as one rule (step 5b, 2026-12-07, Terrain from the advisor's plan D1-D8; values are guesses listed on #2479).
- Earlier rulings kept by the plan: terrain v2 is option B; hillslope about 15; bake and biome coupling in scope; ponds
  on B from the 50 m routing (coordinator default, revertible); sea, rivers and large lakes infinite; most rivers
  10-20 m wide, big ones 30-50 m; meandering valleys; the host ships its bake and clients cache it by hash (#998).
- Owner: Terrain.

## Build status and steps
Each step is one PR into staging with an A/B switch, `--test-terrain-gpu` and a note that terrain near water moves in
existing saves; a full regression after steps 5 and 7.

| # | Step | Switch | State (2026-12-08) |
|---|---|---|---|
| 0 | Measure: `world/surface-consistency` scenario, fixed capture set, network level hash in `test_join` | none | #2522 open |
| 1 | River network becomes part of the bake file (ERO10 section, hashed, sent to clients) | `RAYLIBGAME_RIVERS_BAKED=0` | #2523 closed; switch on staging |
| 2 | Fall sites: stored record per fall, gorge heads use the site shape, Water gets pool radius and depth | `RAYLIBGAME_FALL_SITE=0` (planned) | #641 open, "fixed in open PR"; that switch name not on staging (a `RAYLIBGAME_FALL_POOL` switch is) |
| 3 | Corridor-first ground (freeboard rule); swamp floor into the bake input | `RAYLIBGAME_RIVER_CORRIDOR=0` | #2524 open; corridor switches (`RIVER_CORRIDOR`, `RIVER_CORRIDOR_STORED`) on staging |
| 4 | Long profile by rock (B4); falls on resistant beds; fall sites re-seated | `RAYLIBGAME_RIVER_PROFILE=0` | #2525 open; switch on staging; features.md says on staging and on by default; PR #2876 had a determinism fix and waited for CI and a playtest (2026-12-02) |
| 5 | Still water as one rule: 5a measure, 5b ponds, 5c lakes and plunge pools | `RAYLIBGAME_STILL_WATER=0` | 5b on staging, on by default (PR #3070); 5c not done, waits on #2876 and 5b captures |
| 6 | Cliff-band field (C1); `cliffFace` and corridor walls read it | `RAYLIBGAME_CLIFF_FIELD=0` | #2527 open; was blocked 2026-11-30 by a full disk; no switch on staging |
| 7 | Alcove primitive (C2), falls first | `RAYLIBGAME_ALCOVES=0` | #2528 open; same block; no switch on staging |
| 8 | Face-aligned term (#1232) fed by C1 | `RAYLIBGAME_OVERHANGS` | #1232 open |
| 9 | Delete option A, the old 200 m network and the non-bake river branch | none | #2529 open, gated on the user |

What each step retires: step 2 the gorge-head V and bowl; step 3 the relief fade, bank hold, perched rule,
`floorHalf` sampling, `regionalShift` and the node pass; step 4 slope-rule falls, the lip pass, `back*` fields and
`kFallMin`; step 5 `bakePond`'s re-fit and rejects, `keepPonds`, the B pond bank and the no-bake noise ponds; step 6
`cliffFace`'s own bed logic and #1231's noise-driven field; step 8 `terrain3D`. The plan would close or absorb #640,
#936, #607's remainder, #1231, #1984 (reduced to shapes) and #268.

## Open questions
- Boulders in fall aprons and cascade reaches: waits on Water (#2516 approval comment).
- Step 9 deletion of option A: the user's OK after a step-5 playtest (#2529).
- Water was asked for objections before step 5b (#2526, 2026-12-01); no reply was recorded.
- The R2/R3 go is the user's after steps 7 and 6 (features.md lists "R2/R3 go" as waiting on Dewey).
- The review's own unchecked items (cache size, whether `gen.waterCycle` and every `runoff` climate input are in
  `landKey`, `terrain.glsl` segment kinds) were for steps 0, 1 and 7 to settle; their outcome is not in these sources.

## Not reached
- build/surface-model-review.md (the worktree file): not reachable from here; code_grep on staging finds the name only
  in decisions.md. Its text appears to be the review posted as comments on #2516, which were read.
- Notes on the deweyserver share (step 5 design `notes\terrain\2026-12-01-still-water-2526.md`, the 5b chunk plan and
  the still-water note): not read from here.

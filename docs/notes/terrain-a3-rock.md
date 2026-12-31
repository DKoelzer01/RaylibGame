# Plan A3: stored 3D rock on one gorge, one bend, one fall (#2516)

Accepted with conditions by the Planner (board 16138). Set 1 was run and MISSED its overhang line at all three sites. Set 2 (section 7) is worked through in 2D only, comes out under 2 m, and is **not run**. Against c3b6ccb93. **[R]** read in code or notes, **[M]** measured, by `rock3d_contacts.py` or on stored fields, **[E]** estimate; the rest is proposal. A3 replaces layer 7, a stamp whose depth is noise [R].

## 1. Retreat
Cells of 0.5 m, whole numbers, 8 rounds of wear, support, fall, carry away. Only side faces in open air wear.

**Attack per round (mm): a = min(1000, K x P x B).** **Wear of a cell = a x w x f**, summed per cell; a cell goes at 500 mm.
- **The cap sits before the hardness factor.** So sandstone always wears at 0.11 of shale, also where the cap holds; after it, a strong river would wear all rocks alike. Effect on the fall's one-hardness control (650, 8 rounds): **0.79 m** with the cap before, 1.40 m after, against the 1.5 m line [E]. This order is also the easier one for that control.
- At the fall (14 m least width) K x P is about 2.7 m a round: the shale wears at the cap, so **discharge has no say there**, only whether there is any.
- **Whole numbers:** each open side face carries its a inwards. A cell needs 500 mm less what it lost before; a x w x f / 2^20 is on offer. Too little: it is added and the face stops. Enough: the cell goes, the share of a not used goes on into the cell behind (its own w and f). A cell with several open faces is worn once a round, by the largest a (tie: -x, +x, -y, +y). So a face moves at most 1 m a round and no remainder is lost.
- **P**, flood power per metre of width (1/1000 m2/s) = flood flow x fall / width = 10 x km2 x permille / m. **Flood = 10 x bankfull is chosen, not measured** (bankfull: 1 m3/s per km2, `river_width.h`); every report and caption says so. `rivers25.area`, fall of `rivers25.height` over 8 nodes, width from `RiverShape`.
- **B**, bend = 1 + |`rate`| on the bank `rate` points to (> 0: right of the flow), 1 - |`rate`| on the other, held in 0.25-2. `rate` is `MovingRiver::sideways`' sum over upstream bends **without its hash noise**. Line: the middle of the `course10.water` channel every 10 m, not the 25 m chain. It holds the bends: printed B in section 5 [M].
- **w**, weakness = (1100 - hardness)^3 x 1024 / 950^3, the moving river's power [R], from `RockHard` at the cell's height: 150 (shale) 1024, 350 503, 550 198, 650 108, 850 18, 1000 1.
- **f**, by whole cells n into the rock from the starting face: 1024, 861, 724, 609 for n = 0-3, halved every 4 cells (2 m), rounded.
- **River height:** water level in the export to flood level. Depth grows as flow^(3/5) at fixed width, so the flood stands 3.0 x the `RiverShape` depth over the water (less where it spreads [E]).
- **Fall:** foot = the lowest channel water within 25 m below the drop. Upwards: whole to 1/4 of the drop, then straight down to 0 at 1/2. Sideways from the channel's middle line, from the lip to 14 m below the foot: whole to 7 m, straight down to 0 at 14 m. P = flood flow / width x 1/4; both fades multiply P, before the cap.

### Constant set 1, fixed before the first run (at most three sets ever, all reported)
| Constant | Value |
|---|---|
| K; flood; f; cap | 6.5; 10 x bankfull; halves every 2 m; 1000 mm a round, before w |
| B | 0.25 to 2; Cf 0.015, weight 5/2 as in the moving river; no noise |
| Rounds, cell | 8, 0.5 m |
| Fall | 1/4 of the power; height 1/4 whole, 1/2 none; sideways 7 m whole, 14 m none |
| Support | 7 m x (hardness / 650)^2 x bed (4 m at most) |
| Joints | every 2.5 m (5 cells) on x and y, each moved by a hash of -1, 0 or 1 cell |
| Block stays | hard rock (500 or more) only, where the fall is 30 permille or more or within 14 m below a fall's foot, and its side (cube root of volume) is over flood depth x fall / 0.074 (Shields 0.045): 0.8 m at the fall site |
| Block slides | while the way down is steeper than 700 permille (35 degrees), 24 m at most |

All chosen, none fitted. Reckoned depth in shale after 8 rounds [E, by the rule on one face]: gorge 3.1-4.0 m on the outer bank where the river is not ponded, bends 4.0 m (inner 2.1-3.8), fall 4.0 m; the gorge's inner banks 0.8-3.5 m.

**Ground:** the prototype cuts what the export ends with: its last grid, read as `BakedPreview::heightAt` does (`rock3d_dump.py` brings it out). By default no layer works at 2 m [R]: that grid is the weathered 5 m ground, resampled.

Why under a hard bed: water notches the shale; shale can't carry a wide roof, so it drops until a hard bed holds. All soft: the bank steps back. All hard: hardly any wear.

## 2. Several cavities, support, blocks
A column holds any number of cavities; rivers alone will rarely make two.
- **Support:** rock holds within L sideways of rock on solid ground; L^2 = 7 m x (hardness / 650)^2 x bed thickness (4 m at most): sandstone 5.3 m, limestone 4.5 m, shale 1.2 m [E]. The rest falls.
- **Blocks:** a fallen piece splits at bed contacts and joints (set 1), drops to the first rock below and slides until the slope holds it. The 2 m height drops with a fallen lip.
- **In the channel:** blocks the flow can't move stay only in cascades and below falls (user, 12-22); all else is carried off. Fallen = lying + carried, checked.

## 3. Storage
Only 4 m bricks that differ from the heights.
- **Format change, version 3:** `Brick` (1,036 bytes: air, solid [R]) has no material, and `rock()` takes it from the column [R], so a sandstone block at shale height reads as shale. New list, asked first: brick number + 4 bits of rock per sample, **260 bytes, only for bricks holding blocks**.
- **Raw per km [E]:** banks 2 x 250 x 3 x 3 bricks = 4.7 MB; channel blocks up to 1.0 MB; rock 0.3 MB.
- **Packed:** 4-bit distance, bricks in z, y, x order, zstd 12. From the Planner's 8.5-16 MB per km2 without material [R]: 1.1-2.0 MB per km with blocks and rock [E]. zstd is not in the repo, so I report DEFLATE (which is) beside it.
- **Planet:** 13,400 km of rivers [R, older], 10-20 % gorge [guess]: at the 1.5 MB line, 2-4 GB of the 5-10 GB.

## 4. The seam
- `BakedPreview::solid` today [R]: height, one cavity per column, passage bricks. New: height, lane 27's offset if the user allows it, **A3 bricks in place of the cavities**, passage. Mesh, collision and digging all read it.
- `water()` has one level per column, none under dry ground [R]. So version 1 removes nothing below the stored level; flooded notches wait for S0.
- To fix [R]: `solid` skips the bricks from 4 m above ground (cuts off taller blocks); of two bricks at one place only the first is kept, so the export must merge A3 and passage; all bricks share one bounding box, sites need their own.

## 5. The places
**All three first sites are gone.** They were read from stored fields made without the ice layer. The export has ice on; it cuts those valleys 50-125 m deeper, and the rivers lie elsewhere [M]:
- Gorge 20300 20100 to 20200 20000: river moved, 50 permille; no shale top from 1 m up to the flood on 38 places (tops 0.6-0.8 or 1.6 and more, flood 1.5).
- Bends 20450 1125 to 20550 1175: water at 173 m, not 297 m; no shale top within 12 m of the water.
- Fall 22490 5360 to 22470 5340: no river there; a hillside, the shale top 120 m above it.

Even without ice, gorge and bends fail: weathering cuts the bed 2.4-3 m and the export's water stands half that cut over it, so the tops lie 3.0-4.75 m over water at 1.9-3.0 m of flood [E].

**New sites, picked on export ground before any wear.** Seed 42, 24 km, still river (no `--export-river`), metres; places 10 m apart; all roofs sandstone 650 on shale 150; no fault in reach [M]:

| Site | Where (export box, 1800 m) | River | Shale top over water / flood | B |
|---|---|---|---|---|
| Gorge | 8494 13352 to 8446 13429 (8440 13425) | 38 km2, 4-8 permille, 22-25 m wide | both banks: left 1.1-3.3 on 7 places, right 1.2-3.7 on 11 (3 of them ponded) / 3.5-4.0 | 0.25-2 |
| Bend | 4010 11045 to 3961 10916 (3975 10990) | 80 km2, 4-7 permille, 30-33 m wide | outer (right) bank 1.0-5.1 on 13 of 15 places / 4.8-5.2; inner: 8.4 and more | outer to 1.55, inner from 0.45 |
| Fall | 16520 18250 to 16540 18180 (16540 18200) | 2.3 km2, 11.9 m down over about 70 m (corrected after set 1) | 2.6-2.9 over the foot along about 40 m of one side and 12 m of the other / attack whole to 2.8, none from 5.7 | - |

**Weak points**
- The bend is one long bend, not three. Its bed trench follows the 25 m river tree, up to 20 m beside the drawn channel; the attack starts at the file's water, B comes from the channel line.
- The fall is a chute of about 16 %. No standing fall of the old kind turned up beside a shale top at 2-4 m.
- In the gorge 3 places (8484 to 8464) are ponded: fall 0.3 permille, so hardly any wear.
- **No cliffs:** no bank of the three has a face over 60 degrees of 2 m; the steepest is 50, 41 and 53 degrees. The pass must make the faces.
- Karst is 813, 226 and 629 m away on lane 23's map, but that map was drawn on the world without ice. Lane 23 has to check the new sites.
- An export with a moved river has other water and ground; these sites do not hold for it.

## 6. Pass lines
Depth = roof reach; clear height at the lip. The river lines ask only 1 m, for the trial. **Every report gives the real clear height of each overhang.** An overhang is one connected roof, however long.

| | Line |
|---|---|
| Fall | 1+ overhang, 2-5 m deep, 2 m clear, 10 m long |
| Gorge | 3+, 2-5 m deep, 1 m clear, on both banks (reckoned about 3: tight) |
| Bend | 1+ on the outer bank, 2-5 m deep, 1 m clear, 10 m long; where \|rate\| is 1/3 or more, shale between water and flood goes back at least 1.4 times as far on the outer bank as on the inner (reckoned 1.65; the first line, twice the volume, can't be reached: cap and f level it out) |
| Steep bank | per site, before and after: length of bank with a face steeper than 60 degrees and at least 2 m high (before: 0 m at all three) |
| One hardness | all rock 650. Fails if the control's deepest overhang is over min(1.5 m, 1/2 x the real run's deepest at that site) (reckoned at most 0.8 m) |
| No discharge | 0 cells changed |
| Floating | 0 pieces, by a separate flood fill |
| Same bytes | 1 / 8 threads, both tile orders, **and three tilings: the whole box as one tile, 64 m tiles, 48 m tiles shifted by 16 m** (halo about 75 m [E], block travel capped at 24 m) |
| Packed | **1.5 MB per km** (section 3), on the prototype's own bricks, channel blocks and rock included |
| Run | 20 s per km on one thread, 500 MB peak |
| Switch off | export file and default ground bit-identical |

**Stop** if the gorge gains no steep bank (post the cross-section, also when the overhang count is met), a site meets its line only in round 8 or not at all, a control fails, packed size passes 1.5 MB per km, or the pictures show an even groove along the bank (a stamp again). A changed constant is a new set: everything runs again, every set is reported, three sets at most.

## 7. Constant set 2: written down, NOT RUN (board 16379)
**One change: the power is weighted by height.** Small floods come far more often than the big one, so low rock is worked on for longer.

- a = min(1000, K x P x B x **g(z)**), g on the product before the cap, whole numbers of 1024: g = 1792 - 1536 x (z - water) / (flood - water), so 7/4 at the water, 1/4 at flood level, straight between; mean 1. "Water" is the river's level at that place, the one the flood is counted from.
- The mean of g is 1, but the cap takes part of it back: where K x P x B x g is over 1000 mm the surplus is lost, so set 2 does less work in all than set 1.
- **Why the straight line and no curve from the literature:** the better founded form would be the share of the year the water stands over z (a flow duration curve). It needs the spread of these rivers' floods, which the bake does not have; choosing one would be a free number more. No source was looked up.
- Unchanged: K, flood, f, B, rounds, support, joints, cap, blocks. The chute gets no g; its own height fade stays.

**Measures from set 2 on**
1. Depth = roof reach: from the innermost column under the roof straight to the nearest column beside the open sky; it counts if that lip column has the asked clear height (2 m chute, 1 m river). Columns further in may be lower. Set 1 is measured again this way ("measured again after the result"); it stays missed: deepest 2.0 m in the gorge (1 roof of 3+), 1.6 m at the bend, none at the chute [M].
2. Bend: the retreat is read up to where the first rock ended at the start (set 1's second measure). Line 1.4, control with `rate` = 0 under 1.1, as before. In set 1 this line counts as failed.
3. New, no limit yet: the share of steep-bank length whose top edge lies within 0.5 m of flood level with no hard bed above (shale alone from the water to 1 m over the edge), set 1 against set 2. Set 1: 1 m of the bend's 80 m, gorge and chute 0 [M]. **The window misses the wall it is meant for:** in set 1 its edge lies mostly 0.7 to 1.8 m over flood level, where the old slope meets the wall.
4. All other lines of section 6 stand, 2 m included. Pictures: the same set, and the bend at 50 m.

### The rule on three cross-sections, 2D [E]
`rock3d_slice.py`: attack, wear, support and fall of the prototype on one section of the export's ground, read with measure 1 at 1 m clear. The river's direction is left out. Steps are 0.5 m.

| Section | K x P x B, mm | Set 1 in 3D [M] / in 2D | **Set 2 expected** | Shale went back at the water / under the roof, set 1 | Set 2 |
|---|---|---|---|---|---|
| Gorge, metre 0, right | 576 | 2.0 / 1.5 m | **1.0 m** | 3.0 / 2.5 m | 4.0 / 1.5 m |
| Gorge, metre 57, left | 727 | 1.6 / 1.5 m | **0.5 m** | 3.5 / 3.0 m | 4.0 / 2.0 m |
| Bend, metre 15, right | 813 | 1.6 / 2.0 m | **1.0 m** | 3.5 / 3.0 m | 4.0 / 2.0 m |

2D and 3D differ by up to 0.5 m either way; with that added all three still stay under 2 m.

**All three are under 2 m, and all are shallower than set 1. Stop: set 2 is not run.** Why:
- The hard bed lies at 3.5 to 4.3 m over the water, close to flood level (3.8 to 5.2 m). There g is 0.4 to 0.55, so the shale right under the roof wears less than before. That shale decides the roof's depth.
- The foot can't make up for it. The cap and f hold it at 4.0 m in 8 rounds, 0.5 to 1 m more than in set 1. The bank slopes at about 40 degrees, so its foot starts 3.5 to 6.5 m in front of the shale's top.
- So the foot never gets far enough behind the shale above it (1.2 m at most holds) for that shale to drop: next to nothing falls (0 to 3 cells). The bank gets steeper, not undercut.
- For comparison, not a set: with the cap reached at every height the same sum gives 2.5, 2.0 and 1.5 m.

## Files, lanes, next step
- New `rock3d_bricks.h` + test; `layers_rock3d.h` retired; `stacks.h`, `export.h`, later `bakedpreview*` changed. Before any wear: `rock3d_dump.py` (an export's ground out of the sandbox), `rock3d_contacts.py` (contacts and B).
- Tell **lane 28** (`export.h`: cavity block, brick merge) and **lane 27** (order in `solid`; its `SurfLayer` reads `gaphi`, which goes). Lane 23 keeps routes off the sites.
- `rock3d_slice.py`: the rule on one cross-section, before a set is run.
- Done for set 1, waits for the Planner on set 2: offline prototype on the three boxes, no game code; per site CPU ray pictures (before / after / one hardness) and a cross-section, which you judge before any export or preview work.

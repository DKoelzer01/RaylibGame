# Plan A3: stored 3D rock on one gorge, one bend, one fall (#2516)

Accepted with conditions by the Planner (board 16138). Set 1 was run and MISSED its overhang line at all three sites. Set 2 (section 7) is worked through in 2D only, comes out under 2 m, and is **not run**. The wall step (section 8) is worked through in 2D; its 3D trial (section 9) was **run once on 12-31: the gorge meets its overhang line, the bend and the chute miss theirs** (result: section 10; accepted by the Planner, board 17017). The user's decision on what comes next is open. Against c3b6ccb93. **[R]** read in code or notes, **[M]** measured, by `rock3d_contacts.py` or on stored fields, **[E]** estimate; the rest is proposal. A3 replaces layer 7, a stamp whose depth is noise [R].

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

## 8. The wall step, 2D sums only (board 16509)
**Written and pushed before the first sum.** Set 1 stays missed, set 2 stays not run, its weight g is dropped; this is no set 3. No C++ and no wear run in 3D. The ground of the five sections was read beforehand (heights, beds, slopes), no wear was worked out.

**Why:** the river works only from today's level to flood level, on a finished bank. Real walls are older: soft beds weather back over the whole wall. Our rock rules do that at 10 m, where a bed of 2 to 4 m is lost.

**Order:** 8 rounds of dry weathering, then 8 rounds of the river as in set 1 (no g). Support and fall after every round, by set 1's code.

1. **Steep ground:** a place that lies between two points 10 m apart across the river, the outer one more than **6.9 m** higher. That is the 10 m rule of `layers_valley.h`, 450 + 1.6 x hardness permille, for shale (150): 690 permille, 35 degrees. Ground under that keeps even the softest bed, so nothing is out of balance there. One number for all rocks: what decides is whether soft rock can lie there.
2. **Dry weathering:** every open side face over the water whose air side is steep ground gets the same attack D a round, at every height. Wear of a cell = D x w x f, both as they are. No discharge, no bend, no height in it.
3. **The new constant: D = 886 mm a round** (under set 1's cap of 1000).
   - Reason: since the valley was cut the hard bed's face has stepped back one to two joint blocks of 2.5 m, middle 3.75 m. A hard bed goes back by breaking, and it can't break further back than the shale under it has gone. So the shale gets 3.75 m in 8 rounds.
   - Sum: with f, 3.75 m of shale cost 0.5 x (1 + 1.189 + 1.414 + 1.681 + 2 + 2.381 + 2.829) + 0.25 x 3.368 = 7.09 m of attack; / 8 = 886 mm.
   - **What it can't do, known beforehand:** by wear alone sandstone goes back 0.5 m. One whole block by wear would take 4.3 m a round, four times the cap. And a sandstone bed of 2.5 m or more holds 4.2 m and more, over the 3.75 m: only thinner beds and thin lower ends of a sloping bed can break.
4. **Break:** set 1's support code lets fall what stands out beyond its span, cell by cell; joints only split what has fallen, as in 3D. So no face is set back to a joint plane.
5. **Scree:** all rock the wall step takes, worn or broken, becomes scree, volume for volume (no loosening counted). A cell of it drops, then slides while the way down over the next four cells is steeper than **700 permille**, with no limit on the way. 700 is `layers_valley.h`'s rest slope for scree and the blocks' slope here; `layers_slopes.h`, which the order names, has none. What comes to rest under flood level within the river's 40 m is carried off. Scree covers the faces behind it, bears rock, does not wear, and moves again when its foot goes. The same holds for rock that breaks during the river's rounds; what the river wears is carried.
6. **Seam:** over the last **5 m** before its upper end the steep ground's attack falls straight to 0. 5 m is half a 10 m cell: no closer does the 10 m rule know the edge. At the foot there is no fade. Nothing under the water wears.
7. **f in the river's rounds** counts from the face the wall step leaves, as set 1 counts from the ground it is given.

### The five sections
| Section | River | Steep ground, m over the water | Rock |
|---|---|---|---|
| Gorge, metre 0, right | flood 4.0 | from the bed to 14.0 | shale, sandstone from 4.5 at the surface |
| Gorge, metre 57, left | flood 3.8 | from the bed to 12.6 | shale, sandstone from 3.8 |
| Bend, metre 15, right | flood 5.2 | 0.8 to 8.7; its steepest 10 m are 705 permille, just over the threshold | shale, sandstone 4.9 to 10.2 |
| **New: thick hard bed** (gorge, metre -80, right) | flood 3.4 | 1.2 to 19.9 | shale, sandstone from 9.3, about 13 m thick, 5.9 m over flood level |
| **New: all shale, control** (seed 42, river 9275 1600 to 9075 1550, metre 120, left; 2.2 km2) | flood 0.9 | from the water to 26.4 | shale only |

### What is read
Each section three times: wall only, river only (set 1), both. Once more with all rock 650 (wall and river).
- **Depth** as in section 7, at 1 m clear. Scree counts as ground. **Line: 2 m**, for "both", on the four sections with a hard bed.
- **Upright face:** a stretch of the outline (first ground met at each height, coming from the river) that goes back less than its height / tan 60 degrees. **Line: at least 2 m high within hard rock**, on the same four sections; the face in rock of any kind is given beside it, and both before any wear.
- **Control, all shale:** no roof and no upright face of 2 m. Expected to hold for "wall only"; the river alone may cut one, as at the bend in set 1.
- **One hardness:** deepest roof at most min(1.5 m, 1/2 of the real one).
- **Floating:** 0 cells, by a separate flood fill.
- **Seam:** change of the surface beyond the steep ground's upper end at most 0.5 m; under the water 0.
- **Scree** lying and carried against rock lost, m2 of section (m3 per metre of river).
- **Flood-level line, report only:** an upright face in soft rock with its top edge between 0.5 m under and 2 m over flood level and no hard bed within 1 m of that edge: yes or no.

**Expected by hand:** the river finds the shale already 3.75 m back and adds up to 3 m more at the gorge, so depth may come. An upright face within the hard bed probably not: a 40-degree bed face stays one, except where its thin end breaks.

**After it:** met = the Planner orders the 3D run as a new trial. Missed = no further rule, no other constant.

### Result (2D [E], `rock3d_wall.py`; rule and constant as written above, not touched)
**As written the wall step is MISSED: the thick hard bed gets a roof of 1.0 m, not 2, and the all-shale control gets upright walls.** The three river sections meet both lines.

| Section | Variant | Roof depth, 1 m clear (clear at the lip) | Upright in hard rock: as written / strict | Rock lost, m2 | Scree lying / carried, m2 |
|---|---|---|---|---|---|
| Gorge 0 right | wall only | 1.5 m (2.2) | 4.0 / 1.5 m | 19.0 | 0 / 19.0 |
| | river only | 1.5 m (1.9) | 2.5 / 1.5 m | 10.25 | 0 / 0.25 |
| | **both** | **3.5 m (3.2)** | 6.5 / **3.0 m** | 32.75 | 0 / 20.75 |
| Gorge 57 left | wall only | 1.5 m (1.9) | 3.5 / 1.5 m | 17.25 | 0 / 17.25 |
| | river only | 1.5 m (1.9) | 4.5 / 1.0 m | 12.0 | 0 / 0.75 |
| | **both** | **3.0 m (3.6)** | 4.0 / **2.5 m** | 31.25 | 0 / 20.5 |
| Bend 15 right | wall only | 1.0 m (1.7) | 2.5 / 1.0 m | 13.75 | 0.25 / 13.5 |
| | river only | 2.0 m (2.6) | 3.5 / 1.0 m | 14.0 | 0 / 0.25 |
| | **both** | **3.0 m (3.4)** | 6.0 / **2.0 m** | 27.5 | 0 / 15.5 |
| Thick bed | wall only | 1.0 m (1.9) | 4.0 / 1.5 m | 28.0 | 0.25 / 27.75 |
| | river only | none | 0 / 0 m | 14.0 | 0 / 3.0 |
| | **both** | **1.0 m (1.9)** | 4.0 / **1.5 m** | 42.75 | 0.25 / 31.5 |
| All shale (any rock) | wall only | none | 2.0 / 1.5 m | 62.5 | 0.75 / 61.75 |
| | river only | none | 3.0 / 2.0 m | 3.5 | 0 / 1.0 |
| | **both** | none | 4.5 / **3.0 m** | 66.75 | 0 / 65.25 |

Rock lost = scree + what the river wore. "River only" gives set 1's 2D depths again. Before any wear: no roof, no upright face anywhere.

- **The face measure as written is too loose.** Its stretch may start at the back of the notch, and the lip in front then pays for a 40-degree slope above. "Strict" was **added after the result**: every metre of height moves less than 0.58 m, back or forward. It agrees with the pictures. By it the thick bed misses the face line too; the bend's 2.0 m is just on the line. Steps are 0.5 m.
- **One hardness:** no roof on any section: pass. But an upright face in all-650 rock: 2.0 m strict at both gorge sections, 1.5 m at the bend, none at the thick bed. So at the gorge the face line is no proof of beds.
- **Control:** no roof. Walls: 2.0 / 1.5 m in "wall only", at the rim, where the attack fades out; 3.0 m in "both", at the river. Its rock is not shale alone: a limestone bed (550) lies at and under the water.
- **Floating** 0. **Seam** 0.05 m at most; under the water up to 0.10 m, by the rounding of stored distances (asked: 0).
- **Flood-level line, report only:** as written "no" everywhere. Strict: yes for the shale control, river only, 1.5 m over flood level; in "both" that wall's top is 2.5 m over it, outside the window.
- **Scree:** next to none stays. These banks are steeper than the rest slope, so all but 0.75 m2 runs into the river. No scree foot.
- **Why the depth comes:** the shale goes back twice, 3.5 m dry and about 3.5 m by the river. This leans on point 7: f starts again at the new face. Fixed before the sum, but it is a choice; counted from the old face the river would get less (worked out later: section 9).
- **Why the thick bed fails:** dry weathering alone reaches it. Shale goes back 3.5 m, the sandstone's edge 0.5 m, and under it is a wedge on a 45-degree bank, as in set 1. Nothing of the sandstone breaks; the wall over the river stays a slope with a small nose.

### Where the all-shale bank's steps come from (2D [E], board 16541 item 1; `rock3d_wall.py ... steps`)
**The user said yes to a 3D trial of this rule. It was first stopped here (now section 9): the steps come from the scree rule, not from the cell size, and the cure tried does not remove them.** The rule and constants above are untouched; the variants below are checks only.

Wall only; unevenness = the drawn surface against its own mean over 4 m.

| Variant | Uneven, mean square / most | Steps apart (middle) |
|---|---|---|
| As reported, 0.5 m cells | 0.27 / 0.48 m | 2.0 m |
| Grid moved half a cell out / up / both | 0.24 / 0.26 / 0.17 m mean square | 2.0 / 2.0 / 2.0 m |
| 0.25 m cells, scree looks 2 m ahead as before | 0.25 / 0.56 m | 2.0 m |
| 0.25 m cells, scree looks four cells = 1 m ahead | 0.12 / 0.41 m | 1.0 m |
| 0.5 m cells, scree looks 3 m / 4 m ahead | 0.54 / 0.58 m mean square | 3.5 / 4.0 m |
| 0.25 m cells, scree looks 4 m ahead | 0.62 / 1.15 m | 4.0 m |
| No scree at all | 0.09 / 0.16 m | none regular |
| Cure tried: true slope, 0.5 m cells (unmoved / moved both) | 0.16 / 0.19 m mean square | 2.0 / 2.5 m |

- **Cause:** scree goes on only if the way down over the next 2 m (four cells, point 5) is steeper than 700 permille. This bank slopes at 700 to 790 permille, so a small dent stops scree; scree covers the face behind it, that face stays, and the dent grows. The steps are as far apart as the scree looks ahead, at both cell sizes. No bed makes them, and nothing says that real rock would.
- **Against the test as ordered** (size or place changes = cell artefact): moving the grid moves the steps. At 0.25 m their size stays if the look-ahead stays 2 m, and halves if it stays four cells, which the page's wording allows as well.
- **Cure tried:** the way down read off the true surface instead of whole cells, scree in tenths of a cell, covering its share of a face. No new rule or constant in the wear. Milder, still steps 2 m apart. Letting scree look only at the next cell does not cure it either (0.08 to 0.22 m), leaves 11 to 13 m2 of scree on the bank, and would change point 5.

| Section, both steps | Roof as reported | True slope | Upright in hard rock, strict: reported / true slope |
|---|---|---|---|
| Gorge 0 right | 3.5 m | 3.5 m | 3.0 / 3.0 m |
| Gorge 57 left | 3.0 m | 3.0 m | 2.5 / 2.5 m |
| Bend 15 right | 3.0 m | 3.0 m | 2.0 / 2.0 m |
| Thick bed (missed) | 1.0 m | 1.0 m | 1.5 / 1.5 m |
| All shale (missed) | none | none | upright in any rock, strict: 3.0 / 3.0 m |

So the three river sections do not hang on how scree is counted; next to none lies there.

## 9. The 3D trial of the wall step: lines, written before the run (boards 16541, 16565, 16588)
**The run waited for the user's word**, because the first yes was for after the even steps are cured, and they are not; the user then allowed it uncured (12-31, board 16799). Written before any 3D run of the wall step; the result is in section 10. Rule and constants are those of section 8, **scree too: whole cells, point 5 as written.** For a while (16565) scree was to read the true slope. That was taken back **after the 2D numbers were seen**: on the real banks the true slope read worse, not better (gorge right 0.09 to 0.13 m, chute right 0.11 to 0.146 m), it does not cure the control, and the old reading is the rule the user said yes to. The true slope stays a 2D check, with no 3D run of its own.

**Known before the run, to be named in every report**
- **Miss 1:** the thick hard bed gets a roof of 1.0 m, not 2.
- **Miss 2:** the all-shale control gets upright walls (3.0 m strict).
- **Steps:** on soft banks near scree's 700 permille limit an even flight of steps forms. It comes from how far scree looks ahead: 2 / 3 / 4 m ahead give steps 2.0 / 3.5 / 4.0 m apart. The true slope softens them (unevenness 0.27 to 0.16 m on the control) and **does not remove them**; it is not used.
- **All-shale valleys are an open fault.** Neither this run nor a pass clears the rule for them.
- **Miss 3, expected: the chute** (below). It stays in; another site chosen after seeing the numbers would prove nothing. Beside the miss: the 40 m rule leaves out **873 of its 4,040 m2** of steep ground.

### The chute in 2D [E] (`rock3d_wall.py ... chute`)
Export ground of the site, the fall's attack beside the river's as in set 1, every 5 m to metre 45, then every metre, both banks. The flow's own fall of 16 % along the river is left out.

| Left bank | Roof with 2 m clear, wall only / river only / both | Both, with 1 m clear |
|---|---|---|
| The site, metres 0 to 70 | 0 / 0 / **0 m** | 2.0 m at metre 69 alone (1.3 m clear), else 0 |
| Below its foot, metres 71 to 85, the attack ends at 84 | 0 to 1.0 / 0 to 1.5 / **0 to 1.5 m** (1.5 at metre 73, 1.0 at 72, 74 to 77, 80 and 81) | 0.5 to 1.5 m at metres 71 to 81 |

Right bank: no roof with 2 m clear anywhere.

- **The line (2 m deep, 2 m clear, 10 m long) is missed**, inside the site by everything.
- **Why:** the shale's top lies 2.7 m over the foot. The water stands 0.7 m and more over the foot at every place down to metre 70, so under the hard bed there are less than 2 m of air, however far the shale goes back. Only below the foot is there room; there the depth stays at 1.5 m or less. The 3D run reports metres 71 to 85 too, outside the line.
- Set 1 in 3D had none with 2 m clear either.

### How much hangs on where f starts (2D [E], both steps; `... shade`)
The depth leans on point 7 of section 8: the river's shade f starts anew at the face the wall step leaves.

| Section | f from the weathered face (the rule): roof, clear, upright in hard rock | f from the old face |
|---|---|---|
| Gorge 0 right | **3.5 m**, 3.2, 3.0 m | 3.0 m, 2.8, 1.5 m |
| Gorge 57 left | **3.0 m**, 3.6, 2.5 m | 2.5 m, 2.7, 1.5 m |
| Bend 15 right | **3.0 m**, 3.4, 2.0 m | 2.0 m, 2.9, 1.5 m |
| Thick bed (missed) | 1.0 m, 1.9, 1.5 m | the same |
| All shale (missed) | no roof | no roof |
| Chute, metres 71 to 85, left, 2 m clear | 1.5 m at most | 1.0 m at most (read with the true slope) |

So the choice is worth 0.5 to 1.0 m of roof, and the three river sections keep 2 m without it, the bend just. With f from the old face the gorge's left bank stays under 3 m. **The upright faces do hang on it:** none reaches 2 m then. The rule stays f from the weathered face; every report gives this table beside the 3D depths.

### How much ground the steps can touch [M] (`... banks`)
Share of the bank (over the water, out to 40 m from the river's middle line, every metre, both sides) that is soft rock (under 500) at the surface and slopes at 650 to 800 permille straight out from the river:

| Site | Over the 2 m scree looks ahead | Over 10 m, as the steep-ground rule | Of these, on steep ground, where the wall step works |
|---|---|---|---|
| Gorge, left / right / both | 4 / 10 / **7 %** | 2 / 5 / 4 % | 1 / 7 / 4 % |
| Bend | 8 / 1 / **6 %** | 10 / 2 / 8 % | 2 / 0 / 1 % |
| Chute | 0 / 0 / **0 %** | 0 / 1 / 1 % | 0 / 0 / 0 % |

These three sites hold little of it. An all-shale valley would hold much more, so a pass here does not clear the rule for such valleys.

### New line: no even stripes, as a number
**Measure.** Per bank, on sections straight out from the river, one a metre: how far the surface came down, every 0.5 m outwards; on steep ground over flood level, up to 5 m before its upper end, in stretches of 8 m or more with soft rock at the surface. From it its own mean over 4 m is taken away. Then:
- **uneven** = mean square of what is left (the measure of section 8);
- **comes back** = its correlation with itself, moved 1.5 to 5 m outwards, all sections of the bank together; the best spacing counts. 1 = perfectly regular, 0 = no spacing stands out.

**Line: missed on a bank where uneven is over 0.15 m AND over 0.20 comes back at one spacing.** Less than 20 m of profile on a bank: "too little to say", never "met".
- **0.15 m:** cells of 0.5 m alone, rounded any way, give 0.5 / root 12 = 0.14 m. More than that is relief the rule has made.
- **0.20:** chance gives 0.05, the control without scree 0.06. The control's known steps give 0.91 (old reading) and 0.44 (true slope) for the wall step alone (16 sections near metre 120, the grid in four positions). I first set 0.25; with the river after it the control gives 0.25 at the true slope and slipped through, so I lowered it. The line must catch the steps we know.
- **Near** (added by board 16588, before any 3D run): a bank between 0.10 and 0.15 m whose spacing comes back over 0.40 is reported as "near, look at the picture", never as "met".
- **Any rock** instead of soft is given beside it, without a limit: beds and roofs make steps there that are real.

**In 2D, both steps, every 5 m of river** (`... stripes`); the 3D run reads the old reading only:

| Bank | Old reading: uneven / comes back at | True slope | Soft profile read |
|---|---|---|---|
| Gorge right | 0.09 m / 0.40 at 4.0 m: met, just under the near band | 0.13 m / 0.42 at 4.5 m | 39 m |
| Chute right | 0.11 m / 0.41 at 4.0 m: **near, look at the picture** | **0.146 m** / 0.81 at 3.5 m | 27 m |
| Gorge left, bend left and right, chute left | too little to say | too little to say | 0 to 8 m |
| **All-shale control** (metres 100 to 140, left) | 0.29 m / 0.55 at 4.0 m: **MISSED** | 0.24 m / 0.25 at 4.0 m: **MISSED** | 150 m |

- **Only two of the six banks have enough soft wall over flood level to be judged.** Both stay under 0.15 m, the chute's right bank by a hair (0.146; against a bare 0.144 it would miss), but in both one spacing does stand out. So faint stripes are to be expected there.
- **At these two banks the true slope is no better than the old reading, rather worse.** The softening shown in section 8 holds for the control.

**Stripes in 3D are a missed line:** reported, no tuning of the look-ahead. That would be a question for the user.

### All other lines
- Section 6 as it stands, but for the two lines worded anew below: gorge 3+ on both banks, bend 1+ and chute 1+ (2 m clear), 2 to 5 m deep; one hardness, 0 floating, same bytes over threads and tilings, 1.5 MB per km. Depth by section 7, measure 1.
- **Not measured by the run, and listed so in the report:** 20 s per km (needs a quiet machine; later, only if the pictures make the rule worth keeping) and switch off = same bits (needs no site: the export of base and branch is compared apart).
- **Faces by the strict measure only** (section 8): every metre of height moves less than 0.58 m, back or forward.
- **Seam** 0.5 m at most at the rim. **Under the water** unchanged but for rounding (up to 0.10 m in 2D); the run gives how far the drawn water line moves, m, and says whether a picture shows it.
- **Pictures by day:** the three sites near and from 50 m, before and after side by side, and a view along each of the two valley sides in low sun, so that steps would show. Each of these names whether the stripe line judges its bank (in the 2D sums: gorge right and chute right).
- **Runs:** every site and picture part is a run of its own, so that a slow one does not cost the others; all build one commit, and the report gives it with the binaries' sha256.
- One run, no constant changed after it. A fresh review of page and code comes first.

### How the rule is read in 3D (`rock3d_bricks.h`, `Set::wall`; off = set 1's bytes)
- **Across the river** (section 8, point 1) = straight away from the nearest place on the middle line. The 10 m rule is read on that way, in half metres; the first stretch of steep ground counts, as in 2D.
- **40 m:** it counts only if it begins within the river's 40 m of point 5; no new number. What it leaves out, m2 in plan, read off the ground without any wear [M]: **gorge 113 m2** (2,559 worked), **bend 0** (260), **chute 873** (4,040); with the 30 m of river worked above and below each site 346 (4,047), 0 (260) and 1,266 (8,050). At the bend the wall step has little ground to work on.
- **Scree** goes cell by cell the steepest of eight ways, as set 1's blocks do; 2D has two. Its way has no limit, so tiles can agree only while it stays well under their halo of 76 m; the run gives the longest.
- **No joint blocks:** by point 5 all rock that breaks is scree, in the river's rounds too, and what rests under flood level within 40 m is carried off. So with the wall step on, the rule of section 1 for blocks that stay in a chute is not used.

### Two lines of section 6, worded anew before the run (board 16681)
**Bend ratio.** The wall step moves both banks whatever the river does, so **the river's own part counts**: retreat after both steps less retreat after the wall step alone, outer over inner, by the second measure (section 7). Line 1.4; the control (`rate` = 0, own part) under 1.1.
- This wording reads higher than the first one (made valley: **1.34 against 1.16**, control 1.00) and was chosen after seeing that. **The made valley misses 1.4 both ways. A miss is expected; nothing is tuned after it.**
- The run prints both ratios side by side, and both banks' retreat in metres (made valley, own part: outer 3.25 m, inner 2.41 m).
- Own part 1.4 or more but the ratio as first written under it: "met for the river's own part, missed as first written", never simply "met".
- Inner own part under 0.5 m (one step of the measure; 0 or less included): "not readable", which counts as NOT met. The control is read the same way.

**No discharge.** Dry weathering has no discharge in it, so: **without discharge the river's rounds change nothing after the wall step** (same bytes). This is a code check, not evidence about the rule. The first wording stays where it can hold: wall step off and no discharge, 0 cells changed. Both are unit tests.

### 2D against 3D on one section
Chosen before it was worked out: gorge, metre 0, right (the first of section 8). Worked out: the bricks of that one bank for 6 m of river either way, more than the 5.3 m a sandstone bed may stand out, so the unworn sides hold nothing up at the section. **Not the site.**

| Gorge, metre 0, right | 2D (`rock3d_wall.py ... section`) | 3D (`section` mode) |
|---|---|---|
| Wall only: roof (clear), upright in hard rock, strict | 1.5 m (2.2), 1.5 m | 2.0 m (2.5), 1.5 m |
| **Both: roof (clear), upright in hard rock** | **3.5 m (3.2), 3.0 m** | **3.5 m (3.0), 3.0 m** |
| First rock on the way out, 28 heights, 3D less 2D | - | wall only -0.26 to +0.20 m, both -0.31 to +0.20 m; mean size 0.11 m |
| Scree lying, floating | 0, 0 | 0, 0 |

So on this section the port does what the 2D sum does, within a cell. It is one section only: nothing is shown yet for the bend, the chute or how roofs join along the river.

## 10. The 3D site run of the wall step: result (12-31; boards 17016, 17017)
Run once, at 9c8acf02d, 12 parts, all rc 0, none rerun. Seed 42. **Flood = 10 x bankfull is chosen, not measured.** No constant changed, nothing tuned. **Gorge meets its overhang line; bend and chute miss theirs.** Stopped here.

### Misses and open faults
1. **Chute overhang: MISSED, as expected.** Inside the site one roof with 2 m clear: left, metres 66-70, 1.6 m deep, none of it 2 m deep. Below the foot, outside the line: left, metres 71-85, 1.6 m deep, 2.4 m clear (2D: 1.5 m). The 40 m rule also leaves out 873 of its 4,040 m2 of steep ground.
2. **Bend overhang: MISSED.** Right (outer) bank, metres 7-20: 3.0 m deep, 2.7 m clear, but 2 m deep over only 7 m of river; 10 m asked.
3. **Under the water unchanged: MISSED at all three**, 0.45 / 0.45 / 0.36 m (gorge / bend / chute; line 0.10 m).
4. **Even steps are not cured.** The stripe line says met on all three banks it can judge, but the picture of the bend's left shale bank shows even stripes. The line does not catch them.
5. **All-shale valleys: open fault.** Nothing here clears the rule for them. The bend's left bank is such a bank: 60 of its 61 m of steep bank are in shale alone.
6. From 2D, not worked out again in 3D: the thick hard bed gets 1.0 m (line 2 m); the all-shale control gets upright walls.

### The lines
| Line | Gorge | Bend | Chute |
|---|---|---|---|
| Overhangs 2-5 m deep | **met**: 3 of 3+ (left 1, right 2), from round 1 on | **MISSED**: 0 of 1+ | **MISSED**: 0 of 1+ |
| Deepest, with the asked clear height | 4.0 m | 3.0 m | 1.6 m |
| Ratio outer / inner, 1.4 | - | met: 1.43, control 0.89 (see below) | - |
| Steep bank before / after (left, right) | 0, 0 / 51, 57 of 121 m: gained | 0, 0 / 61, 18 of 141 m | 0, 0 / 6, 0 of 71 m |
| Upright in hard rock, strict, 2 m or more (left, right); tallest | 32, 26 m; 3.5, 3.0 m | 0, 3 m; 1.0, 2.5 m | 4, 0 m; 2.5, 1.5 m |
| One hardness | 0.0 m: met | 0.0 m: met | 0.0 m: met |
| No discharge (code check) | same bytes: met | met | met |
| Floating pieces | 0: met | 0: met | 0: met |
| Same bytes, 1 / 8 threads, three tilings | met | met | met |
| Packed, zstd 12 (1.5 MB per km) | 0.28: met | 0.24: met | 0.48: met |
| Peak memory (500 MB) | 244: met | 235: met | 340: met |
| Seam at the rim (0.5 m) | 0.10: met | 0.03: met | 0.23: met |
| Under the water unchanged but for rounding (0.10 m) | **MISSED: 0.45 m** | **MISSED: 0.45 m** | **MISSED: 0.36 m** |
| Water's edge moved, most / mean (report only) | 6.63 / 1.23 m | 29.35 / 0.56 m | 8.99 / 0.47 m |
| Even stripes, left bank (uneven, comes back, profile) | too little to say (0 m) | met by number (0.557 m, 0.00, 58 m); **picture disagrees** | too little to say (0 m) |
| Even stripes, right bank | met (0.056 m, 0.29, 153 m) | too little to say (0 m) | met (0.074 m, 0.00, 108 m) |
| 20 s per km | not measured | not measured | not measured |

No line came out "near" or "not readable". Switch off = same bits was not measured by the site run; compared apart on 12-31 (base f53d76d4f against b6cb546db, 1800 m boxes at the three sites): same size and sha256.

**The gorge's three roofs** (exactly the three asked): left 50-88, 4.0 m deep, 38 m long where 2 m deep, 2.4 m clear at its deepest; right 0-23, 3.5 m, 20 m, 3.0 m clear; right 87-119, 3.0 m, 21 m, 1.1 m clear at its deepest, just over the 1 m asked.

**The bend ratio proves nothing new.** River's own part and as first written are both 1.43 (outer 3.12 m, inner 2.18 m; control with `rate` = 0: 0.89). The wall step takes 0.00 m at the 71 places this line reads, so these are set 1's figures again.

**Where f starts** (2D beside 3D; f from the old face was not run in 3D). 3D is the best place of each roof, not the same section as 2D.

| Section | 2D, f from the weathered face (the rule): roof, upright in hard rock | 2D, f from the old face | 3D: deepest of the roof there; tallest upright face on that bank |
|---|---|---|---|
| Gorge 0 right | 3.5 m, 3.0 m | 3.0 m, 1.5 m | 3.5 m; 3.0 m |
| Gorge 57 left | 3.0 m, 2.5 m | 2.5 m, 1.5 m | 4.0 m; 3.5 m |
| Bend 15 right | 3.0 m, 2.0 m | 2.0 m, 1.5 m | 3.0 m; 2.5 m |
| Chute 71-85 left, 2 m clear | 1.5 m at most | 1.0 m at most (true slope) | 1.6 m |

### What the pictures show (lane 12's `drafts/a3-pictures/wall3d/`, not in the repo)
No camera stands on the worn bank itself. No see-through holes or floating pieces seen in these views.
- **Water off the bed:** at the bend's left wall a slab of water with an upright edge, higher than the water before it (the export's water has such steps; the bank used to hide this one); at the gorge a thin film with comb-like edges over the worn floor; at the chute water on the worn shelf, apart from the stream.
- **Gorge:** a real overhang with deep shadow, the best picture of the run. But one dark band at one height along the whole left view, near the even groove section 6 warns of; even stairs in the roof's lower edge; even ribs on the sandstone above (the stripe line judges soft rock only).
- **Bend:** right, a clear roof that ends abruptly downstream; left, a grey shale wall with even stripes, cut off at one height under green ground that juts out.
- **Chute:** a low slot and a scooped hollow that stops dead downstream; on the far slope the worked stretch ends in a hard edge. The seam line reads the rim only, not this end along the river.
- Green and tan flecks at the upper edge of bare rock at all sites, also with one hardness.

**Runs:** one commit, but not one game_tests binary (4 different sha256, one per sandbox slot; cause not looked into). stacksim is the same in all parts, and every part of a site printed the same brick hash (gorge f5cf68297612a95d, bend 793ee2fae0ce0ed8, chute 70f58f1eda5207f4).

### Planner's record and the open question
"Overhang line met at 1 of 3 places; under water unchanged missed at all three; the page's stop rule holds. No set 3, no tuning." (board 17017)

The user is asked to choose; **the answer is open**:
- A: keep the rule only where hard rock lies over soft at the river.
- B: one more round for bend and chute.
- C: no overhangs from the bake.

## Files, lanes, next step
- New `rock3d_bricks.h` + test; `layers_rock3d.h` retired; `stacks.h`, `export.h`, later `bakedpreview*` changed. Before any wear: `rock3d_dump.py` (an export's ground out of the sandbox), `rock3d_contacts.py` (contacts and B).
- Tell **lane 28** (`export.h`: cavity block, brick merge) and **lane 27** (order in `solid`; its `SurfLayer` reads `gaphi`, which goes). Lane 23 keeps routes off the sites.
- `rock3d_slice.py`: the rule on one cross-section, before a set is run. `rock3d_wall.py`: section 8 on five sections, with pictures; section 9's sums. `rock3d_wall.h`: the trial's measures in 3D.
- Done: set 1 (missed), the 2D sums of set 2 (not run) and of the wall step, the wall step's port with its measures, and the site run (section 10). **Next: the user's decision (open).** No game code.

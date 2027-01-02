# Plan A3: rock overhangs only where hard rock lies over soft rock at the river (#2516)

Design page. **The rule is built in the prototype and was run once on the three sites, 01-01 (section 11): the gorge keeps its three overhangs and the firm lines are met; stripes, the step at the edge and jumps along the river are missed.** Sections 7 to 9 are counts from stored fields and the 12-31 state; section 10 is the lines as fixed before the run and goes over the tables of sections 2, 4 and 5. It follows `terrain-a3-rock.md` ("the old page"), whose 3D run of 12-31 (9c8acf02d) it reads.

**The user's answer (A):** keep the rule, but only where hard rock lies over soft rock at the river. Banks of soft rock alone stay as the bake makes them. Small or missing overhangs at bends and chutes are accepted.

So the ribbed shale wall on the bend's left bank goes. Set 1's constants and the wall step's 886 mm stay as they are. There is no set 3.

Marks: **[R]** read in code or in the run's logs, **[M]** measured, **[E]** worked out by hand or in a scratch sum, **[I]** inferred, not shown. The rest is proposal.

## Where the rule works
**Test, per metre of river and per bank.** Go straight out from the river's middle line over the old ground, up to 40 m. The place is open if, between water level and flood level + 1 m (the Planner, 01-01; section 7), a cell of hard rock lies directly on a cell of soft rock at the ground's surface. Hard is 500 or more, as in the code today [R]; the weak sandstone and limestone beds (350) count as soft.

**Fields it reads, all stored before any wear [R]:**
- ground height;
- the rock column: `bed`, `seq` and the province fields, in the export file as `bed`, `seq` and `massive`;
- water level;
- for flood level: `rivers25.area`, the fall of `rivers25.height`, and the width from `RiverShape`.

**Strength s.** s is 0 at every closed place. Inside an open stretch it rises in a straight line to 1 over the first 10 m of river from each end. Both attacks, the river's and the dry one, are multiplied by s after the cap, in 1/1024.
- So where the soft bed thins out, dips under the water or rises over flood level, the overhang gets shallower over 10 m and ends. Nothing outside the open stretch is touched.
- **The 10 m are a new number** (the Planner: yes). Reason: the river's width, fall and level are known every 10 m, no closer. 5 m (the wall step's fade) was tried on paper first and is too short: at full attack the first metre would already go back about 2.5 m [E]. With 10 m it is about 1.4 m [E].

**What opens, going by the 12-31 run.** Its "ledge" measure counts metres with harder rock on shale between water and flood. It skips some places, so these are low counts [M]:

| Bank | Gorge | Bend | Chute |
|---|---|---|---|
| Left | 43 of 121 m | none | 3 of 71 m |
| Right | 114 of 121 m | 104 of 141 m | 3 of 71 m |

**Lines**
- Closed banks: 0 bricks beside places with s = 0. The bend's left bank must come out with none.
- Gorge: the old line stands, 3 or more overhangs, 2 to 5 m deep, 1 m clear, on both banks. **It is at risk:** the run had exactly three, one with only 1.1 m clear, and the fade shortens them. If it is missed, that is reported and nothing is tuned.
- Bend and chute: depth and length are reported, with no limit.
- One metre of closed bank inside an open stretch would cut a roof in two. The number of such gaps is counted from the stored ground before any wear and reported.

## 1. The bed under water
**Why it moved by 0.45 / 0.45 / 0.36 m.** No cell under the water level is attacked. Two things in the code lower the rock there all the same [R]:
1. **Storing.** `store()` spreads each lost cell over its neighbours, half a metre each way, also downwards past the water level. And the worn floor lies on a cell boundary, so up to a quarter of a metre over or under the water. A scratch sum on an even bank gives up to 0.31 m from this, by the run's own measure [E].
2. **The wrong column's level.** `wear()` asks the water level of the air cell, not of the rock cell it takes. Where the level steps between neighbours, rock under its own level is open to attack.

The first does not reach 0.45 m in the scratch sum. That the second makes up the rest is **[I]**: the run prints the largest change only, not where it is.

**Change:** rock under the water level of its own column is never taken, and the stored rock is never less than the old rock below that level. In the scratch sum the change under the level is then 0.

**Does the river still carry the same flow?**
- The flow itself cannot change: it is the upstream area, 1 m3/s per km2, and the cut does not touch it [R].
- **Whether the channel carries that flow at the drawn level was never checked, before the cut or after.** The still river's level is not worked out from the flow. It is the ground plus half of what weathering cut from the bed (`export.h`) [R]. Example, gorge metre 64: the cut picture shows about 4 m of water; the depth for that flow is 1.3 m [M, read off the picture].
- At flood the channel is wider after the cut, so the flood stands a little lower: 0.07 m in the gorge, 0.11 m at the bend, in the middle [M, section 8]. The attack does not take that into account.
- The fault of the export is filed apart: #6809.

| Line | Pass | How measured |
|---|---|---|
| Rock under the water | 0.10 m at most | every column, old and new surface, both cut off at the water level |
| Room for the flow at the drawn level | 0.98 to 1.02 of before, every metre of river | sum of depth^(5/3) over the cross-section (Manning) |
| Flow the section carries at the drawn level, against area x 1 m3/s | reported, before and after | same sum, n 0.035, the stored fall |
| Flood level with the new section | reported | same sum at 10 x bankfull (chosen, not measured) |

## 2. Water on the worn floor and the slab edge
**Who works out the water today: nobody, after the cut.** `SampleGrid` in `export.h` writes the level per 2 m node, before A3. It also carries each level three nodes out under the dry bank, where the ground stands less than 1.5 m over it. In the preview, `BakedPreview::water` only blends those numbers [R]. When the bank goes, the carried level comes into view: that is the film on the floor and, most likely, the slab at the bend [I].

The level also **rises downstream** in places [M]: bend, metre 0 to 20, from 140.14 to 141.34 m; gorge, metre 80 to 90, by 0.29 m.

**Proposal: the export does it, in one more step after A3.**
1. One level per metre of river: the highest stored level from that place downstream. Water cannot stand lower than the water it has to flow over. No new number.
2. The attack, the floor and the drawn water all use this one level.
3. The worn floor ends at the level or up to 1/16 m over it, rounded up, so it is a dry bench at normal water.
4. Water is drawn where the new ground lies under the level and is joined to the channel.

Inside the sites this raises the water by up to 1.20 m at the bend and 0.80 m in the gorge, not at all in the chute [M]. It moves the band the river works on, so the results there will differ from 12-31. **Over whole worlds it raises far more (section 9).**

| Line | Pass | How measured |
|---|---|---|
| Level along the river | never rises downstream | every metre |
| Water on the worn floor | 0 m2 | columns the cut changed whose new floor lies under the level |
| Upright water edge | 0 m | wet column beside a dry one whose ground is more than 0.10 m under that water |
| Step between two wet neighbours | the fall of the river's level between their places + 0.10 m | every pair of 0.5 m columns |

In the game, S0 works out a river's surface itself from bed and flow (`s0profile.h`), but no S0 file reads the baked preview yet [R, this branch].

## 3. The hard end along the river
**Causes [R]:**
- The trial works 30 m of river past each end of the site, at full strength up to the last metre.
- The chute's extra attack stops 14 m below its foot with no fade along the river. This fits the hollow that "stops dead" [I].
- Steep ground counts or does not count as a whole, per way out (it must begin within 40 m), so two neighbouring ways can differ.

**Change:**
- In the bake a river has no site end: the rule runs along the whole river, and s is the only thing that ends it.
- The trial works 100 m past each end and is judged, and photographed, only inside.
- The chute's attack fades to 0 over its last 7 m below the foot, as it already does sideways.
- The 40 m rule is left alone. If it makes an edge, the line below shows it.

| Line | Pass | How measured |
|---|---|---|
| Jump along the river | 0 places over 2.0 m | how far the face went back, per half metre of height, on neighbouring ways 1 m apart, both banks. Places where the rock in the face changes, or where the old ground jumps as much, are listed apart |

## 4. The frayed upper edge of bare rock
**Cause [R]:** it is the picture's paint. A point is green if its surface lies within 0.2 m of the old ground and is flatter than 44 degrees. Near the upper edge the loss fades through 0.2 m on ground stored in half-metre samples, so single samples fall on either side. That it also shows with one hardness fits this.

**Change, in the picture only:** the loss is averaged over 2 m before it is compared with 0.2 m. The 0.25 m step line is read on the ground itself, not on the averaged loss. What the game will draw there (soil, grass, rock) is open (below).

| Line | Pass | How measured |
|---|---|---|
| Loose flecks | at most 1 per 10 m of edge | patches of green or bare rock under 1 m2 within 3 m of the edge, seen from above |
| Step in the ground at the edge | 0.25 m at most | old against new surface across the edge |

## 5. The stripe line
**Why it said "met" on the striped bank [R]:** it reads only steep ground over flood level, in stretches of 8 m or more, and looks for spacings of 1.5 to 5 m. Most of that wall was cut by the river, under flood level: only 1,972 of the bend's 32,846 worn cells are dry weathering [M]. Stripes from half-metre cells on a 35-degree bank would be about 0.7 m apart, under the shortest spacing it looks for [I].

**New line:**
- Read all worn ground from the water up, in any rock, every 0.1 m along the way out.
- Take away the surface's own mean over 2 m. Line up the sections of 10 m of river by height, and average them. Stripes along a bank stay, chance roughness cancels.
- **Pass: 0.03 m at most** (root mean square) in every 10 m of river. Rounding to 1/16 m gives 0.02 m on one section, far less on ten [E].

**Test of the line itself, before any new wear:** read on the stored bricks of 12-31 (`bend.bricks`), it must say MISSED on the bend's left bank, and "met" on the same bank before the cut. **If not, the line is dropped** and a person judges stripes from the low-sun pictures. The limit is not moved to make it fit.

## 6. Time
The 3D work is done per region, in the background, before the player gets near, and gives the same bits in whatever order the regions are done. So the number that counts is seconds per km against how fast a player travels along a river: at 20 s per km one thread makes 50 m of river a second [E].

**Line: 20 s per km of river worked, one thread, on a quiet machine** (load under 2 before the start, median of three runs, each site). 500 MB peak, as before.
- From the busy machine on 12-31, no measurement: gorge 25.4, bend 22.2, chute 45.2 s per km [M, load about 90].
- Not measured. A whole world's gorges at once (the old page's guess of 1,300 to 2,700 km: 7 to 15 hours of one thread) is never needed.

## Lines kept from the old page
One hardness, no floating pieces, same bytes over threads and tilings, 1.5 MB per km, seam at the rim 0.5 m, switch off = same bits, no discharge. The bend's ratio of outer to inner bank goes: its inner bank is no longer worked.

## 7. Where the rule opens (counted 01-01, seed 42, no wear)
Per metre and bank: a hard cell on a soft one, the hard cell one of the two uppermost of its column, their boundary between the stored water level and the upper limit [M]. A "gap" is closed bank between two open stretches.

| Site, bank (m) | Flood: open, gaps | Flood + 1 m | Flood + 2 m |
|---|---|---|---|
| Gorge left (121) | 64, 0 | 87, 1 (16 m) | 91, 1 (16 m) |
| Gorge right (121) | 121, 0 | 121, 0 | 121, 0 |
| Bend left (141) | **0** | **0** | **0** |
| Bend right (141) | 117, 1 (17 m) | 117, 1 (17 m) | 117, 1 (17 m) |
| Chute left (71) | 2, 0 | 8, 0 | 10, 0 |
| Chute right (71) | 4, 0 | 5, 0 | 5, 0 |

- The bend's left bank stays closed in all three: its lowest contacts lie more than 4 m over the flood, or there is none.
- The never-rising level of section 2 gives the same counts.
- With the hard cell as the surface cell only, counts are up to 4 m lower; with the top four, the same as above.
- The chute stays short: 10 m at most, which the 10 m fade never brings to full strength.

**Recommendation: flood + 1 m.** From the rock:
- Soft rock left above the flood hangs over the worn notch. By the code's own support rule it stands out only 0.6 m as 1 m of shale, 1.4 m as 1 m of weak sandstone or limestone [R]. Over a notch deeper than that it falls, and the hard bed above is the first that holds [I: not run].
- The old bank steps back 1.0 to 1.4 m for each metre of height (35 to 45 degrees) [E]. Of a 3 to 4 m notch, a bed 1 m over the flood still overhangs most; 2 m over, much less is left.
- Flood = 10 x bankfull is chosen, not measured. A switch exactly on it rests on that number.
- The second metre adds little anyway: 4 m of the gorge's left bank, 2 m of the chute's.

## 8. The new lines on the 12-31 state (rebuilt 01-01: export and brick hashes the same)
| Line | Gorge | Bend | Chute | Says |
|---|---|---|---|---|
| Bricks beside places closed at flood + 1 m (left; right) | 69 of 318; 0 of 238 | 299 of 299; 25 of 245 | 278 of 322; 251 of 265 | what the rule has to remove |
| Rock under the water, most (0.10 m) | 1.35 m | 1.19 m | 0.77 m | MISSED |
| Room for the flow, metres outside 0.98 to 1.02 | 0 of 121 | 6 of 126 | 1 of 71 | 12-31's cut, level as stored |
| Flow carried / area x 1 m3/s, middle | 4.3 | 1.4 | 79 | reported; same before and after |
| Flood over the water, middle: before, after | 1.65, 1.58 m | 3.00, 2.89 m | -1.22, -1.22 m | reported; the rule takes 3.92, 4.99, 0.89 m |
| Level rises downstream (never) | 15 of 120 m | 50 of 140 m | 0 of 70 m | MISSED, MISSED, met |
| Water on the worn floor (0 m2) | 545 m2 | 300 m2 | 30 m2 | MISSED |
| Upright water edge (0 m): before the cut, after | 18, 65 m | 98, 177 m | 97, 123 m | MISSED, also before |
| Steps between wet neighbours: before, after | 1033, 1099 | 3956, 4018 | 1375, 1377 | MISSED, also before |
| Jumps over 2 m, inside the site (left, right) | 13, 9 | 4, 15 | 5, 0 | MISSED; the chute's hard end shows |
| Loose flecks per 10 m of edge: before the cut, as painted, averaged | 7.1, 2.1, 1.7 | 3.5, 1.4, 1.4 | 11.5, 5.7, 4.5 | MISSED, **unfit** |
| Step at the edge, 95 % and most, as painted (0.25 m) | 0.26, 3.31 m | 0.44, 3.70 m | 0.21, 0.56 m | MISSED |
| Stripes: 10 m stretches over 0.03 m, left; right | 9 of 10; 11 of 12 | 14 of 14; 10 of 11 | 3 of 7; 2 of 5 | MISSED |

- **Stripes: the line passes its own test.** On the bend's left bank it says MISSED after the cut (0.105 m middle) and met on the same ground before it (0.013 m at most). It also says MISSED on every cut bank, up to 0.58 m in the gorge; it may read the notch's own shape as a stripe [I].
- **Flecks: the line is unfit as written.** It is missed on untouched ground, where the paint's 44 degrees alone makes the flecks.
- **Step at the edge:** the "most" figures are probably real walls and roof lips at the edge [I], which the line does not set apart.
- Level: the water lines take each column's own stored level; the cross-section, rise and jump lines take the highest within 6 m across.
- **Not measurable without the new rule's run:** the closed-bank line itself, the gorge's overhang line with the fade, rock under the water after its change, the water lines after the export's change, jumps, flecks, steps and stripes after the new cut. **Not measured:** 20 s per km.

## 9. One never-rising level over whole worlds (all still rivers of 1 km2 or more)
Raised by more than 0.10 m [M]. "Across" = the highest stored level within 6 m across the river, as the prototype reads it; it takes in bank ground, which makes its worst values too large. "Lowest" = the stored level at the lowest ground there. "Bed" = that ground alone.

| Seed, reading | Length raised | Median | 95 % | Worst | More dry land under water |
|---|---|---|---|---|---|
| 42 across | 85 of 337 km (25 %) | 0.66 m | 3.9 m | 28 m | 72 ha |
| 42 lowest | 75 of 324 km (23 %) | 0.73 m | 3.2 m | 17 m | 54 ha |
| 42 bed | 132 of 400 km (33 %) | 0.95 m | 3.1 m | 20 m | - |
| 7 across | 69 of 237 km (29 %) | 0.64 m | 4.9 m | 24 m | 96 ha |
| 7 lowest | 67 of 227 km (29 %) | 0.67 m | 3.3 m | 18 m | 78 ha |
| 7 bed | 132 of 331 km (40 %) | 0.92 m | 4.3 m | 18 m | - |
| 1234 across | 34 of 141 km (24 %) | 0.41 m | 1.7 m | 12 m | 23 ha |
| 1234 lowest | 34 of 135 km (25 %) | 0.49 m | 1.9 m | 3.5 m | 21 ha |
| 1234 bed | 66 of 179 km (37 %) | 0.71 m | 2.5 m | 12 m | - |

- **Far over the Planner's measure** (a few per cent of length, worst under about 2 m). The cause is in the ground: the bed alone rises on a third or more of the length. So the bed's bumps are looked at first, before one level is built. Which layer makes them (course, fine erosion, weathering) was not looked at.
- It is not a few big sills: on each seed the 10 places that hold most hold 3 to 8 km of the 34 to 85.
- Dry land: a still level per place, followed 100 m from the channel; up to 0.2 % of the land.
- 38 to 94 km of river per world have no stored water at all (#6809).

## 10. The lines, fixed before the run (01-01)
The Planner's decisions: the rule opens up to flood + 1 m, the fade is 10 m, one never-rising level is worked out per site in the prototype, and there is one run. The chute staying nearly closed (5 to 8 m) is accepted.

**Firm, unchanged:** closed bank = no cut at all; rock under the water changed by 0.10 m at most; room for the flow 0.98 to 1.02 at every metre; 0 m2 of water on the worn floor; the gorge keeps 3 or more overhangs (2 to 5 m deep, 1 m clear, both banks), or a plain "missed". Time: 20 s per km.

**Repaired.** Tried on the 12-31 state only (the old rule), never on the new one:

| Line | Pass now | On the 12-31 state: gorge, bend, chute |
|---|---|---|
| Upright water edge | not worse than before the cut, per site | before 18, 98, 97 m; after 65, 177, 123 m: MISSED x 3 |
| Steps between wet neighbours | not worse than before the cut, per site | before 1033, 3956, 1375; after 1099, 4018, 1377: MISSED x 3 |
| Step at the edge | 0.25 m at most; real walls and roof lips left out | most 1.11, 1.21, 0.56 m: MISSED x 3; left out 9, 11, 0 % of the edge |
| Stripes | 0.03 m at most in every 10 m of river, against the cut shape the rule asks for | MISSED, MISSED, met |
| Loose flecks | **dropped** | 2.1, 1.4, 5.7 per 10 m after; 7.1, 3.5, 11.5 before |

- **Before the cut** = the untouched ground, read twice: with the file's water and with the one level. The smaller figure counts.
- **Flecks:** "not worse than before the cut" is met by the 12-31 state at all three sites, and its frayed edge is the fault the line was made for. So it can't see that fault. The figures are still printed.
- **Step at the edge, what is left out.** A real wall: within 1.15 m of the bare side the new surface drops 2 m or more (the old page's steep bank, 60 degrees over 2 m). A roof lip: open air under the top rock within half a metre. A cut step of 0.25 to 2 m still counts as a fault.
- **Stripes, the cut shape asked for:** at every height the same attacks, weakness and shade eat straight inwards from the old face, without cells; nothing falls in it. Points more than one cell (0.5 m) off are fallen rock or roofs and are left out; their share is printed.
- **Stripes, the line's test: passed both ways.** Bend's left bank on 12-31: 14 of 14 stretches over, 0.119 m in the middle, MISSED. The same bank untouched: 0.013 m at most, met. A made-up valley worn by the new rule reads 0.12 m, MISSED, and its picture does show even ribs along the sandstone. So stripes are to be expected at the sites wherever the rule opens.

**Water after the cut, as built:** each column takes the one level of its nearest place on the river; wet is what lies under it and is joined to the channel. Beyond 45 m from the middle line the file's water stays. Because the water is now made from one level, the two water lines are easy to meet; they say little about the rock.

**Views:** the cameras are chosen on the 12-31 state, built again, so each view is the same as then. Green and bare rock are painted with the loss averaged over 2 m (section 4).

## 11. The run
**Run once, 01-01, at 033856a2b, seed 42, flood + 1 m, 10 m fade.** 21 parts (three sites x seven), all ended without an error, none rerun, longest 540 s. Every part of a site gave the same brick hash: gorge 15d991489bbd68f4, bend 216e5da5aa0c4a61, chute 350444c6516d15ff. The cameras come from the 12-31 state, whose three hashes came out as then.

### Missed
| Line | Gorge | Bend | Chute |
|---|---|---|---|
| Stripes (0.03 m), stretches of 10 m over: left; right | **7 of 7; 11 of 12** (most 0.20 m) | closed; **11 of 11** (most 0.13 m) | **1 of 1** (0.039 m); nothing to read |
| Step at the edge (0.25 m), most | **0.50 m**, 49 of 1093 sides over | **1.02 m**, 192 of 1800 | 0.25 m: met |
| left out as walls and roof lips | 10 % of the edge | 8 % | 7 % |
| Jump along the river (0 places over 2 m): left; right | **6; 2** (most 7.0 m) | 0; **9** (most 30.7 m) | 0; 0: met |
| Upright water edge, not worse than before | **4.5 m** against 2.0 m | 1.5 against 1.5 m: met | **21.0 m** against 20.0 m |
| Time, 20 s per km, **loaded machine (load about 70)** | **23.7** | 14.4 | **30.2** |

- Upright water edge: the "before" that counts is the untouched ground with the one level. With the file's water it was 17.5, 98.0 and 96.5 m, so all three sites are far better than today; the cut itself adds 2.5 m in the gorge and 1 m in the chute.
- Jumps: on 12-31 they were 13; 9, 4; 15 and 5; 0. The bend's 30.7 m is probably a hump that is gone, so that the next rock is another bank [I]. The chute's hard end is gone.
- Time: median of three, one thread. A quiet figure was not possible. The line asks for a quiet machine, so this neither passes nor fails it.

### Met
| Line | Gorge | Bend | Chute |
|---|---|---|---|
| Closed bank = no cut (closed metres, left; right) | 0 samples lost (34; 0) | 0 (141; 24) | 0 (63; 66) |
| Rock under the water (0.10 m) | 0.00 m | 0.00 m | 0.00 m |
| Room for the flow (0.98 to 1.02) | 1.00 everywhere | 1.00 | 1.00 |
| Water on the worn floor (0 m2) | 0 (12-31: 545) | 0 (300) | 0 (30) |
| Gorge: 3 or more overhangs, both banks | **3: left 1, right 2** | - | - |
| Steps between wet neighbours, not worse than before | 0 | 0 | 0 |
| Level never rises | 0 | 0 | 0 |
| Floating pieces; one hardness; same bytes over threads and tilings; 1.5 MB per km; 500 MB peak | met; 384 MB | met; 270 MB | met; 488 MB |

- **The gorge's three roofs:** left 50-97: 4.0 m deep, 34 m long where 2 m deep, 2.3 m clear. Right 0-23: 3.5 m, 20 m, 3.0 m clear. Right 87-119: 3.0 m, 16 m, 1.3 m clear. Exactly the three asked, as on 12-31: one fewer and the line is missed.
- **Bend and chute, no limit:** bend right 11-20, 3.0 m deep, 6 m long where 2 m deep, 3.0 m clear. Chute: none with 2 m clear.

### What the met lines do not show
- **Rock under the water is met for the one level only.** Where the file's own level stands higher than that, rock under the file's water did go: up to 1.20, 0.62 and 1.07 m. That water is no longer drawn.
- **The water lines are met because the water is now made from one level**, not because of the rock.
- **Room for the flow compares before and after at the same level.** It can't see that the level itself is wrong. In the chute the drawn water carries about 79 times the river's flow (27 to 469), the same before and after: #6809.
- **Loose flecks (line dropped beforehand):** before and after, painted by the ground itself: gorge 7.0 and 2.7, bend 2.7 and 1.6, **chute 3.3 and 16.1** per 10 m. So the reworded line would have been met twice and **missed at the chute**, where the pictures show the fault plainly. Dropping it hid nothing here, but it was less blind than the 12-31 state made it look.

### What the pictures show
- **Gorge: the best so far.** Deep dark roofs on both banks over a dry bench, no film of water, no flat combs. Wrong in them: even ribs run up and along the sandstone (side-right worst); the left roof's lower edge still goes down in even stairs; the roof ends abruptly at metre 48, beside the closed 16 m; the upper edge of bare rock is still toothed; a thin broken green line runs along the water.
- **Bend, left bank: untouched and green.** The ribbed shale wall is gone.
- **Bend, right bank:** one cave-like roof with a small square tooth of sandstone at its edge. To its left and right a bare shale bank with fine even ribs, little overhang. The cave's side wall is one sharp step.
- **Chute:** a small dark hole 8 m wide at the foot, with no roof to speak of. **Green flecks in rows over a strip of the sandstone above it, all the way up the slope:** wear far too thin to see changes the paint there.
- **Chute, water:** the one level fills the channel from bank to bank, metres deep in the cut pictures. It reads as a calm lake on a slope, not as a chute. Before, it was broken tiles of thin water. Neither is right.
- No floating pieces, no see-through holes in any view.

## Order of work
1. Done 01-01: the new lines on the 12-31 state (section 8), the open places and gaps (section 7), the level count (section 9).
2. Done 01-01: the Planner's word on the upper limit (flood + 1 m), the changes above in the prototype, the lines repaired (section 10).
3. Done 01-01: the **one** run of the three sites (section 11). Stopped; next is the Planner's word.
4. The bumps in the bed (section 9).
5. Done 01-01: the ribs' test and the **one** second round (sections 13 and 14). Stopped; next is the Planner's word.
6. Change 4 is dropped; changes 1 and 2 without it have never been run. Before the switch goes ON: the ribs (section 15, design only), next its 2D test, once the Planner has read it.

## Open
- Why the bed moved 0.45 m and not 0.31 m (point 1).
- What the game draws at the upper edge of bare rock. Averaging in the pictures is fine as long as the 0.25 m step line is read on the ground itself.
- What makes the bed rise downstream (section 9).
- The still river's level does not come from its flow. That is a fault of the export, not of A3: #6809.
- The gorge's drop of 1.9 m between metre 70 and 80: a real sill, or another product of that level.
- Valleys of soft rock alone are left as the bake makes them. The even steps the wall step gives there are avoided, not cured, and may still show in soft beds above a hard one.
- Inside tight bends neighbouring columns can belong to places far apart, so s can jump there.
- Faults: the prototype's rock has no broken zone, the bake's `RockHard` has.

## 12. Causes of four faults of the run (01-01, no new run, nothing tuned)

Read from the run's bricks and logs and the sites' exported ground, rebuilt without wear (export hashes as in the run). Small scripts: `tmp/a3f/`.
**[M]** measured, **[R]** read in code, **[I]** inferred. Code is in `src/engine/stack/`.

**1. Stairs under the gorge roof. The guess holds.**
- [R] A cell takes the rock at its own point, whole (`rock3d_bricks.h:163`). It is worn away or it stays, so the boundary sits between two samples.
- [M] 67 % of 1,395 underside points lie within 1/16 m of that half-way height (even spread: 38 %). Against the bed's true boundary they are off by 0.12 m in the middle, 0.34 m at the 95 % mark.
- [R] The true height is known: bed offset (between the 2 m nodes) plus whole metres. `kept()` (`:354-375`) already puts the worn floor at the water level to 1/16 m.
- **Change:** the same rule in `store()` for a worn soft cell under a hard cell that stays: put the surface at the bed's boundary. Samples only; wear and fall are unchanged. [I] not tried.

**2. Sudden ends. Not the fade, not a gap in the contact: the dry wear is on or off.**
- [R] A column gets dry wear only if its way out rises more than 6.9 m in 10 m (`rock3d_river.h:43,170-176`, `rock3d_bricks.h:136-139`). The fade multiplies what that test lets through (`rock3d_open.h:37-44`).
- [M] Gorge left: the face went back 1.1 m at metre 51 and 3.3 m at 52; the rise crosses 6.9 at 52 to 53 (6.3, 7.0). At 48 to 51 there is about 1 m of river wear and no overhang: the bank there is gentle, and the notch is less than its set-back. Overhang: 0.0 m up to 51, 0.7 at 52, 2.3 at 55.
- [M] Bend cave: back 6.6 m at metres 14 to 21, 3.2 m at 23, where the strength is 1.0. Rise 7.0 to 7.7 at metres 12 to 16, 6.5 and less from 17. [I] Same switch; my river line is rebuilt from the log and off by up to about 3 m, so the metres do not match exactly.
- [M] The 30.7 m "jump" is no end of wear. At metres 83 to 89 the first rock at 0.13 m over the water is a bar in mid-channel; it is worn to the water and the reading runs on to the far bank, 28.6 m out.
- The gorge's start at 48 beside 16 closed metres is the contact gap, and meant.
- **Change:** give the steep test the same 10 m ramp along the river as "open" (dry attack only). [I] It shortens or lengthens roofs, so the gorge's line of three must be read again.

**3. Ribs. Cause not found.**
- The run's 0.13 to 0.20 m are how deep (root mean square against the asked shape), not how far apart.
- [M] Spacing on the thinly worn ground (cut under 1.5 m): about 2.0 to 2.6 m out and 2.5 to 3.3 m along, on gorge sandstone and bend shale alike; 0.03 to 0.08 m deep. The peaks move with the smoothing window: weak figures.
- [M] Not the cell or the solver's step (0.5 m), and only 2 to 5 % of the ripple keeps step with the cells' height levels.
- [I] The bend's 0.5 m levels on its 0.25 slope lie 2 m apart, which would fit; the gorge's (slope 0.75) lie 0.7 m apart, which does not. So "one cause" is not shown. Other 2 m lengths: the export's nodes, the shade's half length.
- [R] The game's rock detail does not smooth. It adds its own courses (0.5 m in shale, 1.75 m otherwise; `rock_detail.h` on `terrain/rockdetail-hook-2516`), up to 0.5 m. [I] It may hide ribs of 0.05 m, and would lie on top of deeper ones. Only a picture can say.
- **Change:** none proposed. Next would be a made even slope at two angles and the spacing read on it (a run, so not done).

**4. Green flecks (chute).**
- [R] Paint: a point turns green if it faces up (under 44 degrees) and the loss averaged over 2 m is under 0.2 m (`rock3d_look.h:275`). Thin wear flattens spots of a steeper bare face.
- [M] 1,174 lowered columns: half by 0.125 m or less, 90 % by 0.25 m or less, steps of 1/16 m. The flecks (38 columns found this way) lost 0.125 m in the middle; only 34 % of them have a mean loss under 0.1 m.
- **So 0.1 m is too small.** It would leave two of three. **0.25 m** (the paint's 0.2 plus one step of 1/16) takes all with a mean loss under it and 92 % by their own loss.
- **Change:** in `store()` (`:377`), where a patch's wear never reaches 0.25 m, leave the ground untouched. Fade it in from 0.25 m, or its rim is a new step. [I] It would also drop about 9 in 10 of the chute's lowered columns; the deep hole stays. Gorge and bend were not counted.

**One change for several?** No. 1 touches only the undersides, 2 only where dry wear acts, 4 only thin wear. 4 might also lessen thin ribs [I], not the gorge's deep ones.

## 13. The second round: changes and lines, written before it ran (01-01)
Planner's order (board 17392). Same three sites, seed 42, same constants. One run, then stop. Switch: `RAYLIBGAME_ROCK3D_RIVER=2`; with `=1` everything is section 11's run.

| Change | Rule | Line |
|---|---|---|
| 1 Stairs | In `store()`: where a soft cell is worn away under a hard cell that stays, the surface lies at the bed's true boundary, in either cell. Samples only. | Underside off the boundary: 1/16 m in the middle, 0.10 m at 95 % (was 0.12 and 0.34); read as in section 12 |
| 2 Ends | The dry wear times a 10 m ramp along the river, inside the steep stretch: 1/10 at its first metre, full 10 m in. A column still needs steep ground on its own way, so no gentle bank gains any. | No jump over 2 m per metre along the face at gorge left 45-60 and bend right 5-30, a bar in the channel left out |
| 4 Flecks | A top that came down less than 0.25 m is the old ground again; from there it fades in and is whole at 0.5 m. Per column; the underside of a roof is not touched. | Share of lowered columns dropped at all three sites; no roof, cave or bench of the last run lost by it |
| 5 Ribs | Only if the ribs' test finds the cause and its cure holds there (below). | none |

- All firm lines of section 10 stay, and the gorge's three roofs of 15 m. If the ramp makes one too short, that is a miss with a reason.
- **A bar left out** (new in the reading): at that height the first rock began inside the channel's half width, had open air behind it, and is gone altogether.
- The stripe line's "shape the rule asks for" has the ramp and the 0.25 m in it, since the rule asks for both.

**The ribs' test.** An even slope of 0.25 and of 0.75, shale alone, beside a straight river 20 degrees off the grid. Written down before it ran:
- **If the 0.5 m levels make the ribs,** the floor of whole cells is a staircase with a step every 0.5 m / slope: 2.0 m at 0.25, 0.67 m at 0.75. The samples stand 0.5 m apart, so 0.67 m cannot be stored: it comes back as a longer wave. Straight along the grid that wave is again 2.0 m, so **the spacing alone cannot tell levels from "always 2 m"; the crests' direction can.** With 20 degrees: at 0.25 2.0 m with crests along the contour; at 0.75 **1.28 m with crests 61 degrees off the contour**.
- **If the shade's half length makes them:** 2 m with crests along the contour at both. The export's nodes cannot show here: between them an even slope is exact.
- **A cure tried in the same test** (`Set::even`): the top's loss is replaced by its mean over 2 m, by no more than 0.25 m, which is the most whole cells can be off; real steps stay. It holds if the ribs' depth at least halves at both slopes.

**The ribs' test, read (01-01, a47c75ee7, run once). Cause found, cure not good enough: ribs stay named, change 5 is not in the round.** Ripple of the cut less its own mean over 4 m, rims left out [M]; the two banks are mirror images, so this is one reading, not two.

| Slope | Strongest wave | Asked by the levels | Ripple (rms), now and with the cure |
|---|---|---|---|
| 0.25, river wear | 1.98 m, crests along the contour, 0.09 m high either way | 2.0 m, along the contour | 0.084, 0.062 m |
| 0.75, dry wear, lower part | 1.32 m, crests 64 degrees off the contour, 0.05 m | 1.28 m, 61 degrees | 0.070, 0.038 m |
| 0.75, dry wear, upper part | 2.69 m along the contour, 0.05 m; 1.32 m at 64 degrees, 0.04 m | 1.28 m, 61 degrees | 0.072, **0.078** m |

- **Cause: the 0.5 m levels**, at 0.75 folded by the 0.5 m samples into a slanting wave. The shade would give 2 m along the contour at 0.75 too; that is not there. On ground that lies along the grid the folded wave is 2 m again, which is why gorge and bend looked alike [I].
- Not explained: the 2.69 m row on the upper part of the 0.75 slope.
- The cure takes the two waves away (to 0.02 m or less where they were read), but the ripple halves at neither slope as a whole, new blotches come in where its 0.25 m limit sets in, and the river-worn foot of the 0.75 slope stays as it was. `Set::even` stays off. A real cure would store where a face stands inside its cell, which changes the wear itself: not small.

## 14. The second round, read
**Run once, 01-01, at 5ce8bff11, `RAYLIBGAME_ROCK3D_RIVER=2`.** 21 parts, longest 600 s. Gorge side-right was cut off when the machine's session ended and left no result; that part alone was started again. No finished part was rerun. Every part of a site gave the same brick hash: gorge 2eebb4279329a8f9, bend b592393e022c2a1f, chute 6786d96a754905b9. Cameras: the 12-31 state, hashes as before. Nothing was tuned. Stopped here.

### The new lines
| Line | Gorge | Bend | Chute |
|---|---|---|---|
| 1 Stairs: underside off the bed's boundary, middle (1/16 m) | 0.02 m (was 0.12): met | 0.02 m (0.13): met | not read |
| 1 the same at 95 % (0.10 m) | **0.14 m** (0.34): MISSED | **0.11 m** (0.33): MISSED | not read |
| 2 Ends: no jump over 2 m at the named place | left 45-60: none: met | right 5-30: none: met | - |
| 4 Lowered columns left as they were by the 0.25 m rule | 2,782 of 10,417 (27 %) | 2,446 of 6,944 (35 %) | 1,035 of 1,147 (90 %) |
| 4 Roofs lost by it (same state with and without it) | none | none | none there |
| 4 Bench at the water, last run to this one | 692 to 621 m2 | 517 to 433 m2 | 21 to 14 m2 |

- **Stairs, why 95 % is missed:** 96 of 1,522 undersides in the gorge and 23 of 395 in the bend are over 0.10 m off. Most (80 and 23) lie up in the hard bed: there the hard cell itself is gone, and the rule only speaks where it stays [I].
- **Ends, a second reading** from the bricks on my rebuilt river line (off by up to 3 m): gorge still 2.4 m at metre 58, high on the face (2.5 in the last run); bend 1.5 m at most (2.4).
- **Bench:** no bench is gone as a whole, so the line holds only in that sense. Of what was lost, 20, 60 and 5 m2 are the old ground again, a strip along the water that stood little over it. The rest is worn less.

### The firm lines
| Line | Gorge | Bend | Chute |
|---|---|---|---|
| Three roofs of 15 m, both banks | **35, 19, 17 m long: met** (34, 16, 20) | - | - |
| Jumps over 2 m in the whole site, left; right | **5; 5** (was 6; 2) | 0; **21** (0; 9) | 0; 0: met |
| Step at the edge (0.25 m), most; sides over | **0.62 m**; 274 of 1,004 (0.50; 49 of 1,093) | **0.88 m**; 251 of 483 (1.02; 192 of 1,800) | **0.75 m**; 12 of 24 (0.25: met) |
| left out as walls and roof lips | 28 % (10) | 42 % (8) | 37 % (7) |
| Stripes (0.03 m), stretches over, left; right | **7 of 7; 10 of 10** | closed; **11 of 11** | nothing to read |
| Upright water edge, not worse than before | **3.0** against 2.0 m (4.5) | 1.5 against 1.5: met | 20.0 against 20.0: met (21.0) |
| Time (20 s per km), **loaded machine, load 62 to 71** | 19.3 (23.7) | 11.1 (14.4) | 24.4 (30.2) |

- Met at all three: closed banks 0 samples lost, rock under the water 0.00 m, room for the flow 1.00, water on the worn floor 0 m2, steps between wet neighbours 0, level never rises, no floating pieces, one hardness, same bytes over threads and tilings, at most 0.89 MB per km raw, peak 390, 278 and 496 MB (line 500).
- Time neither passes nor fails: the line asks for a quiet machine, and this one was not.
- The jump line now leaves out a bar in the channel: bend right metres 84, 85, 89, 90.

### What got worse, and by which change
- **The 0.25 m rule trades one fault for two.** It compares column by column, and the ribs carry neighbouring columns to either side of 0.25 m. So the upper edge frays: loose flecks in the gorge 82 patches before, 236 now (2.7 to 6.8 per 10 m). Between 0.25 and 0.5 m it doubles the slope of the wear, so edge steps grow [I].
- **The new jumps in the bend** are all 0.2 to 0.9 m over the water, with one of the two neighbours hardly worn at all (19 of 20 in my own reading): tongues of old ground left standing at the edge of the bench. On a slope of 0.25 a few decimetres of height are metres along the ground [I: the 0.25 m rule].
- **The ramp takes most of the bend's cave.** Steep ground there is only about 5 m long (section 12), so the ramp stays low (0.1 at metre 15, 0 at 10 and 20). Dry wear falls from 797 to 137 cells. The roof goes from 3.0 m deep and 6 m long (where 2 m deep) to 2.3 and 3 m. Its set-back falls from 6.6 to 4.5 m at most. Accepted beforehand; the loss of the cave is its price.

### What the pictures show (river-run2, same places)
- **Gorge, left:** the roof runs on evenly and its left end closes softly. Its lower edge still goes down in steps, smaller than before: thin brown slabs every few metres. The upper edge is clearly worse, a wide fringe of loose bare flecks in the green. A broken green line along the water, as before.
- **Gorge, right:** deep clean roof over a flat bench. Strong even ribs up the sandstone, as bad as before; a few upright ridges reach down to the lip.
- **Bend, right:** the square cave with its sharp side wall is gone. Now one long low roof, more natural in outline. The sandstone's upper edge is saw-toothed, and a green strip stands between bench and water.
- **Bend, left:** untouched.
- **Chute:** the rows of flecks up the slope are gone (bare columns turned green: 143, now 4). Over the hole, a flecked patch of about 10 m is left where grass was whole before. Water as before: a calm lake on a slope.
- No floating pieces and no see-through holes seen.
- **No picture with the game's rock detail:** that code is on another branch and would have needed a build.

## 15. Ribs: storing where a face stands inside its cell (design, 01-01; 2D test run, result at the end)
The Planner's order (board 17573): ribs are the worst thing left and the **condition before the overhang switch goes ON**. **[R]** read in code, **[M]** measured earlier, **[E]** estimate, **[I]** inferred. Code: `rock3d_bricks.h`.

**First, change 4 (the 0.25 m rule) is dropped.** It frays the gorge's upper edge (82 patches to 236). The price: at the chute it did cure the flecks (bare columns turned green: 143 to 4), so **they come back there**. Changes 1 and 2 **without** 4 have **never been run**: no line may be called met for that state, and section 14's figures are not its figures. It is read once, against the same lines, when the rule goes into the real bake. The code still holds change 4; taking it out comes later.

**What is missing.** [R] How far a face has gone *inwards* is already kept in mm (`lost`). What is not kept is how *high* the rock stands in its cell: at the start a cell is whole or empty (`fill()`), only cells beside open air are worn (`wear()`), and a worn-out cell goes whole. [E] So on a slope of 0.25, a cut of 0.5 m inwards takes 0.5 m off one column in four, where each should lose 0.125 m. That is the rib.

**The change in the wear** (own switch; off = same bits)
1. Each cell gets a **top**: how high its rock stands in it, at the start from the ground's own height.
2. A side face is open from the neighbour's top up to its own, so every cell of a gentle slope is worn, each on its own strip. `lost` counts for that strip. When it is used up, the cell's top drops **to that neighbour's top**, not to nothing. Beside open air, with whole cells, this is today's rule.
3. A round is split into passes of at most one cell. Each pass reads only the state before it. Largest attack first, then the lowest neighbour, then today's order of directions. So the same bits in any order of tiles and threads, all in whole mm.
4. The shade's distance is read at the strip's own height, between two levels. Otherwise it jumps per level and makes new ribs [I].
5. Support and fall count a cell as rock from half full. Undersides stay with change 1, the water's edge with `kept()`. Scree stays whole cells.

**The stored file.** [R] A sample already holds the distance to the surface in 1/16 m, so **format and bytes per brick stay**; only the values change. But `store()` spreads each loss over the neighbouring cells (weights 1 2 1), which would bring part of the ripple back [E]. So where neighbouring tops differ by under 0.5 m, the new top is written directly, as the old ground is; from 1 m on, as today; between them a blend. That blend is the weakest part of the design [I].

**Cost [E], nothing measured**
- Memory: none extra. `lost` needs 9 of its 16 bits; the other 7 hold the top in steps of 4 mm. As an array of its own it would be 2 bytes on about 6 per cell, and the chute (496 MB, line 500) would go over.
- File: about as now (at most 0.89 MB per km raw); perhaps a tenth more bricks at thin edges.
- Time: the wear loop 2 to 4 times as long. Its share of the whole is not known; my guess is 1.3 to 2 times in all. The gorge's 19.3 s per km (loaded machine) would be 25 to 39, so **the 20 s line is at risk**.

**What it cures**

| Fault | How sure | Why |
|---|---|---|
| Ribs, river wear | fairly sure | cause measured (section 13), and this removes it |
| Ribs, dry wear | **open** | scree is a second cause: it made steps 2 m apart on the shale bank at 0.25 m cells too (old page, section 8). In the ribs' test at 0.75 it lay on the slope (60,862 cells; none at 0.25) [M], and may be the unexplained 2.69 m row [I] |
| Fringe | probably most of it | ribs carry neighbours to either side of the paint's 0.2 m [I]. A thin, slowly fading cut can still fray |
| Chute's flecks | probably | thin wear makes flat spots on a steep face; here the face keeps its slope [I] |
| Edge steps | only in part | the first run's 0.50 m in the gorge is one level [I]; the bend's 1.02 m is not. The cut's real end at flood height stays, and so do bed boundaries, still taken per whole cell |

**The smallest test that can prove it wrong:** one section in 2D (a variant in `rock3d_slice.py` and `rock3d_wall.py`), no site, no 3D. Even shale slopes of 0.25, 0.75 and 1.5; cuts of 0.1, 0.3, 1 and 3 m; the grid in four positions. With the same attack at every height the right answer is known exactly: the old slope, moved inwards by the cut. All read on the stored 1/16 m samples. **Lines, fixed now:**

| | Pass |
|---|---|
| 0 The test can see ribs | today's rule reads 0.06 m or more at 0.25 with the 1 m cut, in the middle of the four positions; if not, the test says nothing |
| 1 Ribs, no scree | off the exact slope, less its own mean over 4 m: **0.03 m at most** (root mean square) in every case |
| 2 Ribs, dry wear with scree, at 0.75 | the same 0.03 m, against the same section without scree |
| 3 Fringe | dry wear fading out over 5 m: the loss passes 0.2 m **once**. At 1.5 no spot flatter than 44 degrees |
| 4 Edge | attack ending at one height: the step at most 0.05 m more than the exact shape's |
| 5 Nothing else moved | an upright wall of whole cells: same bytes as today's rule; cells worked forwards and backwards: same bytes |

- **1 missed: the idea is wrong, stop.** No tuning. 1 met and 2 missed (I rather expect it): it cures river-worn slopes only, scree needs its own answer, and the condition for ON is **not** met. 3 or 4 missed: no claim on that fault. 5 missed: a fault in the code, to be mended before anything is read.
- **What 2D can't show:** the slanting waves on ground off the grid, and edges along the river. If all lines are met, the next step is section 13's 3D slope test again, before any site.

### Before the run: how the test reads section 15 (01-01, pushed before anything ran)
Code: `src/engine/stack/rock3d_ribs.py` (new; the two old scripts only gain an empty counting hook). Lines above unchanged. Where the design leaves room, fixed now:
- **Passes.** One pass = every open side takes at most one strip. What is left of its attack goes on behind it in the next pass. A cell is worked once a round, unless its strip was used up. That is today's loop, so upright whole cells can come out the same.
- **A strip that grows** because the neighbour dropped keeps the volume already lost. The design does not say this.
- **Shade:** whole steps to the air of the step's starting face, at the middle height of the strip, read from the starting tops. In 3D those tops would have to be kept beside the cells: **memory the design did not count**.
- **Scree from thin strips:** the worn volume waits in its column until it makes one whole cell. The design does not say this either.
- **Support:** rock from over half full; a thinner rest with no whole rock under it goes too.
- **Storing:** the blend looks at the differences between neighbours up to two columns away, since today's spreading reaches that far. With scree or a hollow within one column: as today.
- **Shapes.** Lines 0, 1, 4: the same attack at every height, 8 rounds, sized for the asked cut; the exact shape uses the cut one row of cells really gets. 10 m at either end are not read. Line 2: a made valley side of 0.75, wall step alone, the slope over flood level and under the fading part. Line 3: the same valley's upper end at 0.75 and 1.5, with and without scree; **both** must pass. Line 4: step between neighbouring columns, over the exact shape's.
- **Which cases decide:** the worst of the four places everywhere but in line 0. Line 1 is decided by its 48 cases.

**Planner's additions (17597), none of them a line:** the river-worn foot and the dry-worn slope of a valley read apart (0.25 river only; 0.75 and 1.5 wall and river); the columns in the blend on their own; open sides and passes of both rules; scree's share of what is left, from the same section with and without it. **The wear loop's share of the whole time: unknown.** The old logs hold whole times only.

**What I expect [I]**
- Line 0 met, about 0.08 m (section 13 had 0.084).
- Line 1: at 0.25 and 0.75 nearly nothing. On an even slope the new rule is exact by its own design, so there the test mostly checks the storing. **And it is too kind:** the steps between columns are whole sixteenths of a metre, so rounding can't show. Three slopes off that beat (0.263, 0.737, 1.471) are read beside the lines. At 1.5 every column lies in the blend: this is where it can fail, above all at the 0.1 and 0.3 m cuts.
- Line 2 missed. Line 3 open. Line 4 met at 0.25, open at 1.5. Line 5 met.
- Sides worked per cell of rock worn: 2 to 4 times today's at 0.25, near today's at 1.5; passes a round about the same.

**First start (dc810c349): stopped at line 5, nothing else was worked out or printed.** The wear was the same as today's cell for cell; forwards and backwards were the same everywhere. The stored samples differed on the upright wall. Mended before the second start:
- **The fault:** the blend looked only at the new tops. At the foot of the old wall these are level, so the top was written directly where today's rule still spreads the loss. Now the larger of the old and the new difference counts. On an even slope the two are equal, so lines 0 to 2 can't gain by it.
- **My check was stricter than the line.** I had also asked for the same bytes with scree lying at the wall. Three samples differ there: scree leaves a step of one cell at the wall's top, and the design writes the top directly at exactly 0.5 m. The line speaks of the wall alone, so with scree the wear must be the same and differing samples are only counted.

### The 2D test, read (01-01)
**Line 1 met, line 2 missed. So the idea holds for river-worn slopes only, and the condition for the switch ON is not met.** Run at 34486bff3, one full run after the stopped start; nothing tuned. Stopped here: no 3D test, no bake code, no scree work.

| Line | Result |
|---|---|
| 0 The test can see ribs | **met**: today's rule 0.115 m (0.06 asked) |
| 1 Ribs, no scree | **met**: worst 0.016 m, 0 of 48 cases over 0.03 |
| 2 Dry wear with scree, 0.75 | **MISSED**: 0.079 to 0.084 m |
| 3 Fringe | met, 16 of 16, **but today's rule passes all 16 too: says nothing about the fringe** |
| 4 Edge | met: never over the exact step (today's rule: up to 0.09 m over) |
| 5 Nothing else moved | met, after one mend (above) |

**Ripple without scree, worst of the four places, m [M]**

| Slope | Today, cuts 0.1 / 0.3 / 1 / 3 m | New |
|---|---|---|
| 0.25 | 0.000 / 0.041 / 0.121 / 0.106 | 0.000 in all four |
| 0.75 | 0.021 / 0.046 / 0.132 / 0.064 | 0.000 in all four |
| 1.5 | 0.012 / 0.046 / 0.089 / 0.067 | 0.000 / 0.016 / 0.016 / 0.016 |
| 0.263, 0.737, 1.471 (beside the lines) | 0.017 to 0.116 | 0.016 to 0.023 |

- **The zeros are too kind,** as said beforehand: on an even slope the rule is exact by design, and steps of whole sixteenths hide the rounding. 0.016 to 0.023 m is the honest figure. Still under 0.03.
- **The blend on its own** (every column at 1.5 and 1.471): 0.023 m at most. It holds. Its price is in the height, not in ribs: a thin cut comes out too shallow. At 1.5 the 0.1 m cut should take 0.156 m off the top and takes 0.06 (today's rule 0.05).

**River-worn foot and dry-worn slope apart** (valley, new rule; today's in brackets), m

| Slope | Foot, river-worn | Slope, dry, no scree | Slope, dry, with scree |
|---|---|---|---|
| 0.25 | 0.000 (0.070) | no dry wear | - |
| 0.75 | 0.000 (0.064) | 0.000 (0.052) | **0.079 to 0.084 (0.052)** |
| 1.5 | 0.000 (0.033) | 0.015 (0.007) | 0.015 (0.007) |

- **The foot is read 2.5 m short of its upper end, chosen after the run.** My first window ran into the cut's upper end and read up to 0.069, 0.060 and 0.220 m there with the new rule. Column by column the foot is even, and the whole excess sits in the last 2 to 7 columns. The cases were worked out once more for that, rule unchanged. No line hangs on it.
- **Scree's share of what is left at 0.75: all of it** (0.000 without, 0.084 with). No scree lies there at the end. It comes to rest after rounds 2 and 4 on about one column in four, shelters the rock under it and then rolls on. That leaves ribs 2 m apart, about 0.2 m high.
- **With scree the new rule is worse than today's at 0.75** (0.084 against 0.052). In this test today's scree never stops on the slope; in section 13's 3D test it did. How thin strips are gathered into whole scree cells was my choice, and may be part of it [I]. At 1.5 scree does not stop and changes nothing.

**Counts (no clock)**

| Slope | Open sides at a round's start, today / new | Sides worked per cell of rock worn (1 m cut), today / new | Factor | Passes a round, both rules |
|---|---|---|---|---|
| 0.25 | 21 / 86 | 4.5 / 18.0 | 4.0 | 1.1, 2 at most |
| 0.75 | 64 / 128 | 4.5 / 8.9 | 2.0 | 1.1, 2 at most |
| 1.5 | 128 / 171 | 4.5 / 6.0 | 1.3 | 1.1, 2 at most |

The factor is the same at every cut; at 3 m both rules need 1.6 passes. **The wear loop's share of the whole time is unknown:** no old log has it.

**Not shown:** the fringe (line 3 can't see it), ground off the grid, edges along the river. **New for the design:** the starting tops must be kept for the shade, memory section 15 did not count (the chute is at 496 of 500 MB).

## 16. Scree: where the ribs we saw are, and the smallest cure (01-01; reading and half a page)
The Planner's order (board 17711). No trial run, no bake code, nothing built for memory. **[M]** measured, **[R]** read in code, **[E]** worked out, **[I]** inferred. Scripts: `tmp/a3i/`.

### Where the ribs are
**Scree is next to nothing in what one sees: at most 0.4 % of the bare surface in the four pictures read.** The ribs in the gorge are on dry-worn bare rock, those in the bend on river-worn rock.

Read from the second round's bricks (with change 4 still in). The pictures were worked out again from the bricks, every 8th pixel. Gorge and bend use the logged cameras. The eye of gorge side-right is not in a log and was fitted to the picture. "Agrees" = same class (sky, water, green, bare) as the picture itself.

| Share of the bare surface on the site [M] | River-worn | Dry-worn | Scree | Bare before, not worn | Distance, middle of the two worn kinds | Agrees |
|---|---|---|---|---|---|---|
| Gorge, near | 44.5 % | 51.9 % | **0.3 %** | 3.2 % | 29 and 32 m | 98 % |
| Gorge, side-right | 52.6 % | 45.2 % | **0.2 %** | 2.0 % | 28 and 26 m | 93 % |
| Bend, near | 91.8 % | 0.9 % | **0** | 7.3 % | 29 m | 99 % |
| Chute, near | 17.1 % | 0 | **0.4 %** | 82.4 % | 22 m | 92 % |

| Whole site, over the water [M] | River-worn | Dry-worn | Scree |
|---|---|---|---|
| Gorge, true area (of it under a roof) | 1,904 m2 (930) | 1,086 m2 (126) | 229 m2 (0) |
| Gorge, ripple | 0.12 m | **0.12 m** (seen near 0.11, side-right 0.14) | 0.06 m |
| Bend, true area (under a roof) | 1,289 m2 (238) | 1 m2 | 0 |
| Bend, ripple | 0.13 m | - | - |
| Chute, true area (under a roof) | 48 m2 (21) | 0 | 1 m2 |
| Chute, ripple | too small to read | - | too small to read |

- **The gorge's scree is 7 % of its worn surface, but out of sight:** nearly all lies on the right bank at metres 100 to 120, about 15 m over flood level and 36 m from the middle line.
- **How it was split:** scree is marked in the bricks. The rest is split by height, up to flood level = river, above = dry. The bricks don't say what wore a place: under flood level dry wear may have worked first, and above it rock may have broken off.
- **Ripple** = root mean square off a plane through the same kind of surface within 4 m, tops only; steps of 0.8 m or more left out. So it is not section 13's figure. Roofs and the walls under them have none. The river-worn figures are weak: they still hold edges of the cut (bend 0.19 m in the part seen). Scree's is read on 387 of 663 columns.
- **Not read:** the 50 m, along and side-left pictures. In the chute's picture much bare rock lies past the site, where no bricks were kept; it isn't counted.

**Small in sight does not mean harmless.** In 2D the scree was gone at the end too, and its ribs stayed in the rock. In the gorge as it is I find no such mark: dry-worn ground of 0.7 to 0.8, where scree can stop, ripples by 0.13 m, ground of 0.8 to 0.9 by 0.12 to 0.14 m. There the 0.5 m levels hide it. **Under the new rule it could come out:** 77 % of the gorge's dry-worn ground is no steeper than 0.95, and up to about there whole cells can hold each other up [E, next part].

### How much comes from gathering into whole cells
**The regular flight of ribs at 0.75: nearly all of it. On banks close to 0.70: only part.**
- **Why it stops** [M, the 2D case already run, worked again unchanged to look inside]: scree goes on while the way down over 2 m is steeper than 0.70. At 0.75 that leaves **0.1 m** to spare. A whole cell is 0.5 m thick, so one lying cell stops the next one 2 m up, and so on to the top. In rounds 2 and 4, at all four places, **all but one or two of the 20 to 22 resting cells** lie only because of the scree below them. The first one stops 1 to 3 m above the flood line; I did not trace why.
- **With true fill heights the chain dies** [E]: each stop can be at most 0.1 m thinner than the one below it, so after about five stops (10 m) nothing lies. At 0.71 it takes 25 stops (50 m), at 0.70 it never ends.
- **Against it, an old result** (old page, section 8): scree in tenths of a cell on the true slope was tried on the all-shale bank of 0.70 to 0.79. Unevenness fell from 0.27 to 0.16 m (0.09 without scree), **and steps 2 m apart stayed**. Scree's own part went from about 0.25 to 0.13 m [E]: half. The rock was still whole cells there.

### The smallest honest cure
**The Planner's candidate: scree keeps its fill height.** The way down is read on rock top plus fill. Scree lays down only what brings that way to 0.70, and the rest goes on. Fill covers only its own height of the face behind. No new constant. The 2 m look-ahead stays, so near 0.70 steps may stay as well.

Not proposed, but smaller: scree lies down only after the last dry round and shelters nothing before. Without scree the 2D slope was 0.000 m. The price is a changed rule: rock under a lying heap would wear as if bare.

**Memory, chute.** Cells counted back from the code's own sizes: 528 x 824 columns, 165 levels, **71,786,880 cells**. That gives 424,630,272 bytes = 405.0 MB, which is what the run printed (gorge 298.5 against 297, bend 185.7 against 185). The process peak adds 91 MB.

| Starting tops + fill | More | Peak (line 500) |
|---|---|---|
| 2 bytes each on every cell | 273.8 MB | 770: no |
| 1 byte each on every cell | 136.9 MB | 633: no |
| Starting tops 1 byte on every cell, fill only where scree lies | 68.5 MB | 565: no |
| **The same, and `deep` and the starting tops freed before `store()`** | 68.5 MB while wearing | **about 455: fits** [E] |

- **What gives: nothing in precision, only the order.** `store()` takes 136.9 MB for `move` while `deep` (42.3 MB) still stands, though it only counts `deep`'s size [R]. Freed first, the peak is 496 - 42 = 454 MB in `store()` and about 428 while wearing, starting tops included. That the peak is in `store()` is inferred.
- **Fill** goes into the list of scree cells the code already keeps: about 16 bytes per lying cell, 1 MB for the 60,862 cells of section 13's slope. What is too thin to lay waits per column: 2 bytes, 0.8 MB.
- **Starting tops** are needed for the river's rounds only; for the dry rounds they follow from the ground's height. The present top stays in the 7 free bits of `lost`, in steps of 4 mm; the 2D test used whole mm.
- If it still does not fit: starting tops only for cells at the surface, 4 bytes each, at most 1.7 MB where a column has one surface. Fewer bits or a smaller window are not needed.

### The one further 2D test (proposal, the Planner decides; not run)
Same section as line 2: made valley, shale, 0.75, wall step alone, 8 rounds, the four places, same window. Only change: fill heights as above, in mm.

| | Line |
|---|---|
| 0 The test sees the fault | whole cells in the same code give 84.1, 78.6, 83.8 and 78.6 mm again; if not, nothing is read |
| **1 Ribs with scree at 0.75** | **0.03 m at most** at all four places, against the same section without scree |
| 2 Nothing lost | rock taken = lying + waiting + carried off, to the mm; cells worked backwards: same bytes |
| 3 Nothing else moved | no scree: same bytes as the last test; upright wall without scree: as today |

- **Printed beside it, no line:** slopes 0.71, 0.80 and 0.90; the lowest 10 m apart from the rest; columns with scree and the thickest fill after each round.
- **Expectation** [E]: about 0.025 m at 0.75, all of it in the lowest 10 m. That is close to the line, so it can miss. At 0.71 I expect ribs.
- **Once, no tuning. Line 1 missed:** ribs are a named fault and the user is asked. **Met:** it holds for 0.75, not for banks at 0.70 to 0.72, and 3D stays unshown.

**Still open, not cured: the frayed upper edge.** Line 3 of the last test says nothing about it (today's rule passes too), and this test does not look at it either.

## 17. The bed's rises: pools, sills, and the cure by cutting (01-01, board 17186 point 3)

Counted from stored fields on whole worlds; no rule and no ground changed. Code `rock3d_sills.py`, run by `rock3d_levels.py`; logs in the lane folder, `tmp/sills/`. Bed = lowest ground on 13 points across, every 10 m. A rise = the bed over the lowest bed upstream by more than 0.10 m (a lake starts anew). **Pool** = rise up to the water depth at its crest (`course10.deep`, middle 0.30 m); **sill** = more. All figures seed 42 / 7 / 1234.

- **Pools** 1,135 / 843 / 520 on 22 / 17 / 9 km. **Sills** 1,971 / 1,531 / 892 on **102 / 120 / 54 km** of 400 / 331 / 179; height middle 1.0 / 1.0 / 0.9 m, worst 17 / 23 / 7 m. With pools up to twice the depth, sills still hold 69 / 87 / 41 km.
- **Which layer makes them** (sills where it adds the most): the ground before any channel (`slopes10`, not one of the four named) 973 / 634 / 413 (48 / 36 / 26 km); **weathering cut** (`weather5`, its bed with pools and shallows) 731 / 760 / 399 (48 / 80 / 26 km); fine erosion 198 / 94 / 55 (4 / 3 / 1 km); the course 67 / 43 / 25, and on average it takes about 1 m off a rise; export sampling 2 / 0 / 0.

**Cut to a falling bed** (pools stay): touches **102 / 120 / 54 km**; cut middle 0.87 / 0.96 / 0.76 m, most 17 / 23 / 7.5 m; 2.0 / 3.2 / 0.6 million m3 (channel width only, banks not counted). Cut only down to one depth over the pool: 64 / 81 / 34 km, middle 0.7 / 0.9 / 0.6 m, 0.8 / 1.6 / 0.3 million m3.

| Dry land newly under water, ha | Raise the water | Cut to a falling bed | Cut to one depth over the pool |
|---|---|---|---|
| Export's level, as the rule reads it | 72 / 96 / 23 | 53 / 61 / 16 | 60 / 74 / 19 |
| Export's level at the lowest ground | 54 / 78 / 21 | 36 / 35 / 11 | 41 / 50 / 14 |
| Level = bed + one water depth | 82 / 164 / 41 | **10 / 16 / 5** | 26 / 45 / 12 |

**The guess "cutting needs far less": only partly.** With the export's own level it saves about a quarter to a half, because that level (ground plus half the weathering cut, #6809) rises and falls by itself. With a level that follows the bed, cutting floods 8 to 10 times less than raising. It does not touch fewer km, and its deepest cuts (7 to 23 m) are no longer a channel fix; what stands there was not looked at.

## 18. The cure for the ribs, built (01-01, the Planner's order 17729)
Section 15's rule in the bake's own prototype, behind `Set::tops` (site runs: `RAYLIBGAME_ROCK3D_RIVER=3`), **off by default**. Scree's fill height is not in it: #6877.

### How it is built, where section 15 leaves room
- **Top:** in steps of 4 mm in the 7 free bits of `lost`. **Starting tops:** 1 byte a cell of the worked levels, in the array that holds the steps to the air today. So nothing more per cell; the steps are looked up when a side is worked. That array is given back before `store()`.
- **Which side counts** (new, not in section 15): the one that takes the most rock, attack x height of the strip; then the larger attack, then today's order. Section 15 has "largest attack first". In 2D a slope has one low side, in 3D two, and then one millimetre more attack would decide which of them counts, cell by cell. With whole upright cells it is today's rule.
- **Lost volume counts whichever side took it** (new): in 2D there was one side only.
- **The water's edge:** a worn cell is laid down to the level only when nothing of it is left; today from half.
- **Scree** stays whole cells; thin strips wait in their column until they make one (as in the 2D test).
- **Both rules are faster** by looking only where air can lie beside rock. Same bits; checked against the earlier runs' brick hashes.

### Lines, written before the first run
**a. Made slope in 3D, without scree.** The 2D test's valley, shale alone, flood 16 m over the water, wall step and river. Slopes 0.25, 0.75 and 1.5 along the grid; 0.25 and 0.75 turned 20 degrees (section 13's test); 0.75 turned 30 degrees. Foot and dry slope apart, in the 2D test's windows, both banks, 40 m of river. Ripple = off the exact old slope, less its own mean over 4 x 4 m, root mean square.

| | Pass |
|---|---|
| 0 The test sees ribs | today's rule over 0.03 m wherever it is read at 0.25 and 0.75 |
| 1 Ribs | the cure 0.03 m at most wherever it is read |
| 2 Bytes | the same with 1 and 6 threads (one tile and 64 m tiles) |

**b. Cost, on the real sites, no line read on their rock.** Memory: the cure's process peak on the chute at most 500 MB, starting tops in it. Time: one thread, the cure and today's rule (the same state without the cure) in turns, three each, same process and same kind of build as all runs before; median of the cure at most 20 s per km **at each of the three sites**.

**c. Only if all of a and b is met:** one run of the three sites with changes 1 + 2 + cure, without change 4. Its lines and expectation are written down before it starts.

**Any line missed: stop, no second try.** Not looked at by a: the fringe, the edge where the attack ends, more than one place on the grid along it.

**What I expect [I]:** along the grid as in 2D, 0.000 to 0.016 m. Turned, 0.015 to 0.022 m, nearly all of it rounding to 1/16 m (an even spread of that is 0.018). Memory about 460 MB. Time is the line most likely to be missed: the chute read 24 s per km without the cure on a loaded machine.

### Read (01-01, both at 21fc229dd, each run once)
**a: line 1 MISSED by one reading of ten, 0.034 m against 0.03. b: met. So c was not run, and nothing was tuned or tried again.** Changes 1 + 2 without 4 stay unread.

| a. Ripple, m (line 0.03) | Today's rule | With the cure | An exact plane, only stored in 1/16 m |
|---|---|---|---|
| 0.25 along the grid, foot | 0.069 | 0.000 | 0.000 |
| 0.75 along the grid, foot; dry slope | 0.064; 0.052 | 0.000; 0.000 | 0.000 |
| 1.5 along the grid, foot; dry slope | 0.033; 0.009 | 0.000; 0.004 | 0.000 |
| 0.25 turned 20 degrees, foot | 0.079 | 0.018 | 0.018 |
| 0.75 turned 20 degrees, foot; dry slope | 0.061; 0.058 | 0.019; 0.025 | 0.019 |
| 0.75 turned 30 degrees, foot; dry slope | 0.043; 0.051 | 0.021; **0.034** | 0.020 |

- Line 0 met (today's rule over 0.03 at 0.25 and 0.75 everywhere). Line 2 met: same bytes in all twelve builds.
- **My expectation was wrong there:** 0.015 to 0.022 m, and the dry slope gave 0.025 and 0.034.
- **What is left** (from the stored output, no new run): with the rounding taken off, about 0.027 m at 30 degrees and 0.017 at 20 [E]. It is the same over the whole window and on both banks, so no edge of the cut. Strongest wave 0.98 m long and 0.025 m high (the old ground's own rounding still in it): two cells. **Grain or ribs is not settled:** the picture's lower right (30 degrees) still shows regular straight bands along the grid (the Planner, 17786). 97 % of the columns lie within one storage step (1/16 m) of each other. Today's strongest wave there: 3.75 m long, 0.042 m high. Picture: `cure/slope-ripple.png`, upper row today, lower row the cure.
- **Why the dry slope and not the foot: not found.**
- The cut is shallower than asked on turned slopes, with both rules: 2.39 m of 2.81 at 30 degrees (today 2.32). Wear goes along the grid only.

| b. Cost, load 46 to 66 | Gorge | Bend | Chute |
|---|---|---|---|
| Time, cure, s per km (line 20): **met** | 11.2 | 8.5 | 15.4 |
| Time, today's rule, in turns | 12.5 | 7.9 | 16.5 |
| Of it wear: cure; today | 0.6; 0.3 | 0.4; 0.2 | 0.2; 0.2 |
| Process peak, cure (line 500): **met** | 359 MB | 265 MB | **467 MB** |
| Arrays, cure (starting tops in them); today | 275; 297 MB | 181; 185 MB | 383 (401,136,384 bytes); 405 MB |

- **The wear was never the dear part:** columns and filling take 60 to 80 %. Today's rule read 19.3, 11.1 and 24.4 s per km before; the look only where air can lie beside rock saved that. Its bricks are the same as in section 14 (2eebb4279329a8f9, b592393e022c2a1f, 6786d96a754905b9).
- With the cure the sites were built for time and memory only. No line, picture or ripple was read on them.

**Not shown:** anything about the sites' looks, the fringe, scree with the new tops, the edge where the attack ends, other positions of the grid. **The condition for the switch ON is not met.**

### The one run of the three sites (the Planner's decision 17786): lines and expectation, written before it starts
**Line 1 of a stays MISSED** (0.034 m against 0.03, dry slope turned 30 degrees), and the line is not moved. **The rule "any miss = no site run" (board 17729, point c above) was lifted AFTER that result was known.** The reason: the condition for the switch ON is "the ribs are cured, or the user accepts them", and only real pictures can answer its second half. Nine of ten readings and the cost lines are met, and today's rule is worse in every reading.

**The run:** gorge, bend, chute, seed 42, code 21fc229dd unchanged, `RAYLIBGAME_ROCK3D_RIVER=3` = changes 1 + 2 + the cure, without change 4. 21 parts as in section 14, same cameras and light (12-31 state), 50 m and side-left views among them. One run, no tuning, no second one whatever it shows. The switch stays off, and the cause on the dry slope is not looked for.

**Is it the same state?** Brick hashes must be those of the cost reading: gorge 5f75c790f7b2efef, bend 4f1245ad9bd50a4a, chute 3d18d40f35cbbc01; cameras' state as in section 14.

**Lines:** all of sections 10 and 13 except change 4's, unchanged. New:

| | Pass | First run; second run |
|---|---|---|
| Ripple per surface (section 16's method, top surface, edges of the cut left out) | lower than in both earlier runs, on every surface read on 300 columns or more | gorge river-worn 0.133; 0.122 m, dry-worn 0.088; 0.123, scree 0.063; 0.063. Bend river-worn 0.147; 0.131. Chute dry-worn 0.065; none left |
| Fringe: loose flecks per 10 m of edge, paint by the ground itself | not more than in the first run, the other one without change 4 | gorge 2.7; 6.8. Bend 1.6; 1.6. Chute 16.1; 44.2 |

- **This ripple is not a's.** It is taken off a plane, so the old ground's own bends are in it: the old ground alone reads 0.04 to 0.06 m under the same columns. 0.03 m can't be asked of it.
- **No stored state is today's rule with 1 + 2 and without 4.** The first run has none of the three changes, the second has all. The comparison is against both and never pure.

**The extra close view.** A dry-worn slope 24 to 36 degrees off the grid, looked for on stored bricks and the old ground: **chute, left bank, metres 60 to 65, 49 m2, 29 degrees, slope 0.88, worn only 0.12 m in the middle.** (Gorge: 24 m2 at left 55 and 18 m2 at right 10; bend: next to nothing.) Camera fixed now: eye 16546.44 18188.86 269.58, to 16553.00 18192.50 265.08, 50 degrees wide; sun from (0.5781, -0.7326, 0.3594), 10 degrees over the slope, diagonal to the grid so that bands along either axis would show. Drawn from stored bricks by my own script, one clay colour. Today's rule = the first run's bricks (the ramp is whole there, change 1 touches undersides only). **Looked for: regular straight bands along the grid.** Wear this thin shows less than the made slope's 2.4 m did.

**What I expect [I]:** the ribs on the gorge's sandstone and the bend's shale mostly gone, ripple 0.05 to 0.08 m, most of it the old ground's. Scree as before or worse (77 % of the gorge's dry ground is flat enough for whole scree cells to hold each other). Stripe line: fewer stretches over, still missed. Fringe: better than the second run in gorge and bend; the chute's flecks come back, since wear of 0.12 m fades through the paint's 0.2 m. Close view: fainter than today, some bands along the grid still there. Jumps, chute water, upright water edge: as before.

### The one run, read (01-01)
**Run once at 21fc229dd, 21 parts, all ended without an error, none rerun, nothing tuned.** (The first start failed before any part began: the script was not executable.) Every part of a site gave the brick hash of the cost reading; cameras and the 12-31 state are those of section 14. All pictures looked at.

**In short: the ribs are gone by eye where they were worst (gorge's sandstone, bend's shale). Both new lines are MISSED, and three lines that the second run met are now missed: 8 floating samples in the bend, a jump at the gorge's named place, and 1 m more upright water edge in the chute (as in the first run).** The switch stays off; whether this is good enough is the user's to say.

**Ripple per surface** (section 16's method), m

| Surface | First run | Second run | With the cure | The old ground alone | Line |
|---|---|---|---|---|---|
| Gorge, dry-worn (3,824 columns read) | 0.088 | 0.123 | **0.064** | 0.054 | met |
| Gorge, river-worn (995) | 0.133 | 0.122 | 0.135 | 0.053 | **MISSED** |
| Gorge, scree (588) | 0.063 | 0.063 | 0.065 | 0.012 | **MISSED** |
| Bend, river-worn (4,299) | 0.147 | 0.131 | 0.138 | 0.046 | **MISSED** |
| Chute, dry-worn (541) | 0.065 | none left | 0.064 | 0.061 | met, by nothing |
| Bend dry, chute river-worn and scree | - | - | too small to read | - | - |

- **The runs don't wear the same columns. On the same ones** (first run to cure; worked out after the result): gorge dry 0.088 to 0.065, gorge river-worn 0.128 to 0.094, scree 0.063 to 0.069, chute 0.065 to 0.066, **bend 0.125 to 0.140**.
- **Bend: the even part is smoother, the rest worse.** Half of the same columns lie within 0.032 m (0.070 before). But 7 % of all columns read are over 0.25 m off and make 74 % of the squared figure, mostly at metres 10 to 40. What they are was not looked for.

**Fringe**

| | Gorge | Bend | Chute |
|---|---|---|---|
| Loose flecks per 10 m, paint by the ground itself: first; second; cure (line: not over the first) | 2.7; 6.8; **3.4 MISSED** | 1.6; 1.6; **3.3 MISSED** | 16.1; 44.2; **16.8 MISSED** |
| The same with the loss averaged over 2 m, as the pictures are painted | 1.8; 5.5; 1.8 | 1.2; 1.5; 1.4 | 13.9; 20.3; 14.3 |
| Step at the edge (0.25 m), most; sides over: cure (second run) | 0.44 m; 18 of 910 (0.62; 274 of 1,004): MISSED | 0.40 m; 31 of 721 (0.88; 251 of 483): MISSED | 0.50 m; 3 of 247 (0.75; 12 of 24): MISSED |

**The other lines, cure (second run)**

| | Gorge | Bend | Chute |
|---|---|---|---|
| Floating pieces | 0 | **8 (0): MISSED** | 0 |
| Three roofs of 15 m | **33, 19, 20 m long: met** (35, 17, 19) | - | - |
| Jumps over 2 m, left; right | 6; 1 (5; 5): MISSED | 0; 0 (0; 21): met | 0; 0: met |
| Named place | **left 45-60: 2.4 m at metre 58: MISSED** (met) | met | - |
| Stripes, stretches over, left; right | 7 of 7; 8 of 12 (7 of 7; 10 of 10): MISSED | closed; 9 of 11, middle 0.054 m (11 of 11, 0.084): MISSED | 1 of 1 (nothing to read): MISSED |
| Upright water edge, line | **6.0 m against 2.0 (3.0): MISSED** | 1.5 against 1.5: met | 21.0 against 20.0 (20.0): MISSED |
| Underside off the bed's boundary, middle; 95 % (0.10 m) | 0.02; 0.11 m (0.14): MISSED | 0.02; 0.11 m (0.11): MISSED | not read |
| Time (20 s per km); peak (500 MB) | 10.9; 359 MB: met | 7.2; 265 MB: met | 12.8; 467 MB: met |

- Met at all three as before: closed banks, rock under the water, room for the flow, water on the worn floor, steps between wet neighbours, level never rises, one hardness, same bytes over threads and tilings.
- **The floating pieces:** 7 of the 8 are in the stored bricks, each one single sample (0.5 m grid, at most 3/16 m of rock), 1.4 to 1.9 m over the water on the right bank: five at metres 43 to 50, two at 134. The eighth lies outside the stored part. In the pictures the place at 43 to 50 is a small tangle of dark holes and spikes where shale meets sandstone (`bend-loose-samples-crop.png`). The first two runs had none.

**The close view: regular bands along the grid on a dry slope about 30 degrees off it?**
- **Chute, fixed beforehand: can't answer.** Today's rule and the cure look alike: an even quilt of dimples in rows along the grid. **The same ground without any wear, only stored in 1/16 m, shows the same quilt.** Wear of 0.12 m is too thin there. Ripple 0.031 today, 0.034 with the cure, 0.018 stored only.
- **Gorge, right bank, metre 13, 30 degrees, worn about 0.25 m: added AFTER the result, same recipe, from stored bricks.** Today's rule: three or four broad dark ribs right across. **With the cure I see no straight bands**, only the storage quilt and one broad shadow. The figures do not back the eye: ripple 0.051 today, 0.058 with the cure, and the strongest waves with it are long and nearly along the grid (4.8 and 2.4 m). 133 columns, much edge.
- **So it stays open.** On the made slope (`cure/slope-ripple.png`, lower right) the bands along the grid are there. No site has a large, deeply worn dry slope at that angle. What the eye does find everywhere in low light is the quilt of the 1/16 m storage.

**What the pictures show** (left the second run, right the cure)
- **Gorge, both banks: clearly better.** The strong ribs up the sandstone are gone; a fine, faint grain is left. The wide fringe of flecks is now one line with small even teeth; some flecks stay at the sides. Roofs and bench as before.
- **Still wrong in the gorge:** the roof's lower edge goes down in thin steps; knobs and four upright ridges along the lip (both already in the second run); the broken green line along the water.
- **Bend, right:** the shale's ribs are gone, the bank is smooth, and the green tongues at the water are gone. The sandstone's upper edge is saw-toothed, with more loose strips and flecks over it. New: the tangle at metres 43 to 50. Left bank untouched.
- **Chute:** the rows of green flecks are back, in a strip all the way up the slope, as in the first run. The worst fault left. The one-hardness control shows them too. Water as before: a calm lake.
- The closed 16 m at the gorge's left end still stop the roof abruptly.

**My expectation:** right on the gorge's ribs, the stripe line, the chute's flecks and its water. Wrong on the bend's and the gorge's river-worn figure (0.05 to 0.08 expected, 0.14 read), on the bend's fringe (not better), and on the jumps (the bend's are gone). The floating samples I did not expect at all.

**Not shown:** today's rule with 1 + 2 and without 4; the game's rock detail; any other seed or site; why any of the faults above comes about.

### The 8 floating samples: the confirming run (board 18378), expectation before it starts
**Reading [I]:** change 1 (`second()`, `rock3d_bricks.h`) puts a lone hard sample back as rock, from the cell flag alone, where the worn volume leaves next to nothing.

**Run, once:** the bend, code 21fc229dd, changes 1 + 2 + cure without 4, with `bedEdge` off and nothing else changed (probe branch `probe/6910-bedoff`, one line in the site test). Read: the `lines` part.

**Expected:** floating pieces 8 to 0. The wear's counts are the same (cells worn 10784, broke 38, carried off 114), since change 1 touches stored samples only. The brick hash differs from 4f1245ad9bd50a4a. Least sure: the one piece of the 8 that lies outside the stored part.

**If the 8 do not go to 0: stop, report, build no cure.**

**The confirming run, read:** once, probe 71ab6f1ba. **Floating pieces 8 to 0: as expected, confirmed.** Wear counts the same (10784, 38, 114), bricks bbe6e0ade79c33d7. Also seen: without the override the bend's deepest overhang reads 1.6 m (2.1 with it), so the override does more than sharpen.

### The cure for the floating samples (board 18378): lines and expectation, written before the run
**Rule** (`second()`, only with `Set::tops`; off, every bit is as before): the override turns a rock sample to air only where nothing is left of the soft cell (`standing()` is 0), and an air sample back to rock only where what is left of the hard cell reaches up to the sample (`standing()` over half a cell, as a whole cell counts as rock when over half full). A sample it does not turn keeps the worn field's value. No small pieces are dropped.

**Run, one round:** gorge, bend, chute, changes 1 + 2 + cure without 4, the 21 parts and cameras of the one run above.

| Line | Pass |
|---|---|
| Floating pieces | 0 at all three sites |
| Bed edges | as sharp as in the run at 21fc229dd, by eye on the pictures (the underside's distance from the bed's boundary is read beside it) |
| Every other count of the `lines` and `counts` parts | within 1 % of the run at 21fc229dd |

No tuning and no second round; a miss is reported as a miss.

**What I expect [I]:** 0 floating pieces in the bend, gorge and chute stay 0. The wear's counts are the same. The edges look the same. The third line is the one at risk: where the override is now held back, figures read off the surface (flecks, step sides, overhang depths) may move by more than 1 %.

### The cure, read: 0 floating samples; the edges and the other counts are MISSED
Run once at faa058f8e, 21 parts, all ended without an error, none rerun, nothing tuned. Unit tests `Rock3d*` (without the site): 28 passed, 3 skipped.

| Line | Result |
|---|---|
| Floating pieces 0 | **met**: gorge 0, bend 0 (8), chute 0 |
| Bed edges as sharp as at 21fc229dd | **MISSED** in the bend: under its small ledges (from 50 m) the straight underside is now toothed and ragged. Gorge and chute look the same |
| Other counts within 1 % | **MISSED** (below) |

- **Bend, step in the ground at the edge:** sides over 31 of 721 to 86 of 916, 95 % 0.25 to 0.47 m, most 0.40 to 0.93 m. Upright any-rock face, right bank: 2 m or more on 1 m to 3 m.
- **Gorge:** sides over 18 of 910 to 20 of 924; the overhang at metres 51 to 107 from 757 to 694 columns (33 to 32 m long), at 88 to 119 from 20 to 18 m, at 0 to 22 from 19 to 18 m (all three roofs still count); right bank upright faces on 23 to 28 m.
- **Chute:** small changes (flecks 16.8 to 16.3 per 10 m).
- Wear counts identical at all three; bytes the same over threads and tilings.
- **Underside off the bed's boundary** (stored bricks, middle; 95 %): gorge 0.019; 0.111 to 0.019; 0.146 m. Bend 0.021; 0.107 to 0.017; 0.051 m, over 188 places instead of 404, so the two bend figures do not compare.
- The tangle at the bend's metres 43 to 50 is gone by eye.
- [I] The teeth are samples the override no longer turns: a thin rest of the soft cell keeps them from going to air, or a hard cell under half keeps them from coming back. Which of the two was not looked for.
- **My expectation was wrong on the edges** ("the same"); right on the floating pieces, the wear and the third line.
- The switch stays off. The new rule acts only with `Set::tops`, so off is unchanged by construction (not re-measured by hash).

### The floating samples, second rule (board 18569): lines and expectation, written before the run
**The cure of faa058f8e was tried and MISSED** (above: toothed undersides, counts moved). Its code is removed; the bed-edge override is again as at 21fc229dd.

**The rule** (`Set::hang`, only with `Set::tops`, both off by default; stored samples only): a sample that the override itself turned into rock goes back to what it is without the override if no chain of rock samples (by faces) leads from it, within 3 steps, to one that is rock without the override too. It reads samples 3 away at most: no flood fill over a tile.

**Run:** gorge, bend, chute, once each. In one process the state with the switch off and on, compared sample by sample; then 10 rounds of both builds in turns on one thread; then the bytes over threads and tilings with the switch on. Unit tests `Rock3d*`.

| Line | Pass |
|---|---|
| 1 Floating pieces in the stored samples | 0 at gorge, bend, chute |
| 2 Every other sample bit for bit as at 21fc229dd | switch off gives 21fc229dd's bricks (gorge 5f75c790f7b2efef, bend 4f1245ad9bd50a4a, chute 3d18d40f35cbbc01); on and off differ only at samples of a floating piece of the off state, rock to air |
| 3 Build time | median processor time with the switch at most 2 % over without, at each site |
| 4 Two tiles | same bytes over threads and tilings |

A floating piece of more than 3 samples that stays, or is not one the rule can take: the line is missed, reported, not widened. One round, no tuning.

**What I expect [I]:** bend 8 samples differ and floating 0; gorge and chute none differ. Time under 1 % more; on this shared machine the noise between two runs of the same build may be larger than the line.

### The floating samples, second rule, read: 0 floating; one sample more than asked, and the time line MISSED
Run once at b10b0dd81, three sites, nothing tuned. Afterwards the rule was only moved into its own function to be tested on made samples (f4f6ecebd): the bend's bytes are the same (56c782a033934770), unit tests `Rock3d*` without the site 29 passed, 3 skipped. No made world of the tests fires the rule (24 tried), so its unit test works on made samples.

| Line | Result |
|---|---|
| 1 Floating pieces 0 | **met**: gorge 0 (0), bend 0 (8, each one sample), chute 0 (0) |
| 2 Every other sample bit for bit | switch off = 21fc229dd's bricks at all three; gorge and chute on = off. Bend: 9 samples differ, all rock to air, **one of them in no floating piece: MISSED by that one** |
| 3 Build time within 2 % | **MISSED** in gorge and bend: processor median +4.0 % (gorge), +6.9 % (bend), -3.5 % (chute) |
| 4 Two tiles | **met**: same bytes over threads and tilings at all three; in the bend a tile border of the 48 m tiling runs one sample from a changed one |

- [I] The one sample more was joined to the ground in the off state only by a chain longer than 3 steps, so the rule as worded takes it. Which of the 9 it is was not looked for. Nothing was widened.
- **Time:** 10 rounds each, in turns on one thread, on a shared machine (load 33 to 104). Rounds of one arm spread by far more than 2 % (gorge without: 14.1 to 18.0 s per km); the least rounds read -3.0, -1.4, -0.8 %. So the line is missed as written, and the machine cannot tell 2 % from noise. Gorge has no changed sample and reads +4.0 %.
- The switch (`Set::hang`, under `Set::tops`) stays off by default.

### The local rule is on under `Set::tops` (board 18640, the Planner, decided after the result)
- `Set::hang` is now on by default. It acts only with `Set::tops`, which stays **off**, and with it all overhangs.
- **The one sample is accepted.** Line 2 stays MISSED on record: one sample at the end of a chain longer than 3 steps makes no visible difference, and gorge and chute are identical.
- **Build time is OPEN, not missed:** the machine could not tell 2 % from noise. It is measured once on a quiet machine, together with the time of all overhang layers, before overhangs are switched on.

### The gorge's jump at metre 58 and the lip (board 18378 point 3; reading of stored bricks and pictures, no run) [I]
- **The 2.4 m jump: a border between two courses, not the override and not a block border.** Shale lies under sandstone along the whole stretch, one sequence (56), no province. The boundary falls about 0.11 m per metre downstream (3.72 m over the water at metre 56, 3.06 at 62). The shale's notch goes 4 to 6 m back, the sandstone over it 1 to 2 m. The line compares the same height 1 m apart, so where the boundary passes a sample height the depth changes by 2 to 3 m. Read offline at metre 58, 3.6 m over the water: 3.9 to 1.6 m (2.3; the run logged 2.4). The same step of 2.0 m is in the second run's bricks, just at the line's limit.
- **The lip's thin steps:** in the first run's picture too, which has no override. [I] The half-metre layers on the dipping boundary: one step every 4.5 m or so, which fits the picture.
- **The knobs:** not in the first run's picture, in the second run's and the cure's, and most stay with the new rule. **Mechanism not named:** the override's remaining cases or the steep test's ramp (both came with the second round); nothing read separates them.

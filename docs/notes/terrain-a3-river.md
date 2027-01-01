# Plan A3: rock overhangs only where hard rock lies over soft rock at the river (#2516)

Design page. Nothing here is built or run. It follows `terrain-a3-rock.md` ("the old page"), whose 3D run of 12-31 (9c8acf02d) it reads.

**The user's answer (A):** keep the rule, but only where hard rock lies over soft rock at the river. Banks of soft rock alone stay as the bake makes them. Small or missing overhangs at bends and chutes are accepted.

So the ribbed shale wall on the bend's left bank goes. Set 1's constants and the wall step's 886 mm stay as they are. There is no set 3.

Marks: **[R]** read in code or in the run's logs, **[M]** measured, **[E]** worked out by hand or in a scratch sum, **[I]** inferred, not shown. The rest is proposal.

## Where the rule works
**Test, per metre of river and per bank.** Go straight out from the river's middle line over the old ground, up to 40 m. The place is open if, between water level and flood level, a cell of hard rock lies directly on a cell of soft rock at the ground's surface. Hard is 500 or more, as in the code today [R]; the weak sandstone and limestone beds (350) count as soft.

**Fields it reads, all stored before any wear [R]:**
- ground height;
- the rock column: `bed`, `seq` and the province fields, in the export file as `bed`, `seq` and `massive`;
- water level;
- for flood level: `rivers25.area`, the fall of `rivers25.height`, and the width from `RiverShape`.

**Strength s.** s is 0 at every closed place. Inside an open stretch it rises in a straight line to 1 over the first 10 m of river from each end. Both attacks, the river's and the dry one, are multiplied by s after the cap, in 1/1024.
- So where the soft bed thins out, dips under the water or rises over flood level, the overhang gets shallower over 10 m and ends. Nothing outside the open stretch is touched.
- **The 10 m are a new number.** Reason: the river's width, fall and level are known every 10 m, no closer. 5 m (the wall step's fade) was tried on paper first and is too short: at full attack the first metre would already go back about 2.5 m [E]. With 10 m it is about 1.4 m [E].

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
- At flood the channel is wider after the cut, so the flood stands lower, by roughly 0.4 m in the gorge [E]. The attack does not take that into account.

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

At the bend this raises the water by up to 1.20 m at metre 0, at the gorge by up to 0.29 m [E, from the 10 m places inside the sites only]. It moves the band the river works on, so the results there will differ from 12-31.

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

**Change, in the picture only:** the loss is averaged over 2 m before it is compared with 0.2 m. What the game will draw there (soil, grass, rock) is not decided anywhere I found: open.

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
**Line: 20 s per km of river worked, one thread, on a quiet machine** (load under 2 before the start, median of three runs, each site). 500 MB peak, as before.
- From the busy machine on 12-31, no measurement: gorge 25.4, bend 22.2, chute 45.2 s per km [M, load about 90].
- At 20 s, the old page's 1,300 to 2,700 km of gorge (its guess) would take 7 to 15 hours of one thread. So this has to be background work per region, or much faster.

## Lines kept from the old page
One hardness, no floating pieces, same bytes over threads and tilings, 1.5 MB per km, seam at the rim 0.5 m, switch off = same bits, no discharge. The bend's ratio of outer to inner bank goes: its inner bank is no longer worked.

## Order of work
1. Measures only: the new lines, read on the 12-31 state. Lines 2, 3 and 4 must also say MISSED where its pictures show the fault; one that does not is reported as unfit. The chute's end is not in the stored bricks (they hold the site's own metres only), so that state is built again and its hash compared.
2. Count open places and gaps from the stored ground. No wear.
3. The changes above, then **one** run of the three sites with the same views, after the Planner's word. Then stop.

## Open
- Why the bed moved 0.45 m and not 0.31 m (point 1).
- The still river's level does not come from its flow. That is a fault of the export, not of A3.
- The gorge's drop of 1.9 m between metre 70 and 80: a real sill, or another product of that level.
- Valleys of soft rock alone are left as the bake makes them. The even steps the wall step gives there are avoided, not cured, and may still show in soft beds above a hard one.
- Inside tight bends neighbouring columns can belong to places far apart, so s can jump there.
- Faults: the prototype's rock has no broken zone, the bake's `RockHard` has.

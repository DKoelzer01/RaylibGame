# Overhangs away from water: shelters one can build under (#6802, part of #2516)

Design page. **No change to the bake.** The 2D sums were run on 2027-01-01 and **stopped the trial** (section g); no 3D run. The same sums on ground benched by hand (section h) fail too: **#6833 does not give these shelters, and their floor is too steep to build on.** Another cause is needed; two are named there. It follows `terrain-a3-rock.md` (the wall step and the support rule) and `terrain-a3-river.md`.

The user: "What about overhangs away from water? I want some around to be able to build around and under, not just near water."

Marks: **[M]** counted from stored fields, **[R]** read in code or older pages, **[E]** worked out by hand, **[I]** inferred, not shown. The rest is proposal.

## In short
- **Steep ground with hard rock over soft is not rare away from water. It is common**, on all three seeds. The three river sites were not typical: beside rivers ground over 45 degrees is about two fifths to two thirds as common, and over 60 degrees less than half.
- **Upright walls are missing.** The steep ground is smooth: it runs at 50 to 60 degrees through hard and soft beds alike. Nothing in its shape shows the beds.
- So no new pass for big cliffs is needed first. The pass that makes the shelter has to make the wall above it as well.
- **Cause: water seeping out where limestone lies on a thin shale bed.** That fits about one place per hilly km2 on two seeds and one per 5 km2 on the third.
- **Old river banks (section i): the last river run does not make the size** (4.0 m deep at most at 3 m clear, no floor under it), and the default bake keeps no record of where a river ran.
- **Today's support rule can't carry 5 m there:** limestone stops at 4.5 m, because the rule counts at most 4 m of bed. This needs a decision (c).

## a. Cause
| Process | What it does | Use |
|---|---|---|
| **Seepage** | Rain sinks through the hard, jointed bed, meets shale, runs along it and comes out at the face. Wet shale crumbles and goes back; the hard bed stays as a roof. | **The cause.** Known from real rock shelters (from general knowledge, no source looked up) |
| **Break-off** | The roof's thin front edge falls where it stands out too far. This leaves an upright face above the shelter. | Comes with it: the support rule we have |
| Dry weathering (the wall step) | Shale goes back evenly over the whole steep face, 3.75 m in 8 rounds [R]. | Not enough alone: in 2D the thick hard bed got a roof of 1.0 m [R] |
| Cliff foot | Moisture and frost at the foot of a wall. | No rule of its own; needs walls we don't have |
| Fallen blocks | Gaps under big blocks. | Too small to build in. The wall step turns all fallen rock into scree [R] |
| Wind in dry land | Sand wears only the lowest metre or two; salt makes small hollows. | Not for 5 m. The places listed have 785 to 1634 permille rain [M]; where dry land lies was not counted |

**Where the seepage rule opens** (all from stored fields, no noise, nothing placed):
1. more than 50 m from a drawn river, a lake or the sea;
2. a hard bed (500 or more) bare over a soft one, on ground of 45 degrees or more over 10 m, with at least 4 m of hard rock over the place 5 m further in;
3. the soft bed is 3 to 8 m thick and lies on hard rock. That hard rock is the **floor**, and the soft bed's thickness is the clear height;
4. the bed dips out of the hill by 10 permille or more, so that the water comes this way.

**Honest about the numbers:** 45 degrees, 4 m and 3 m were set before the first count. The 8 m and the dip rule came after it, when it was clear that far too many places open without them.

**Not used:** the stored springs (`under25.spring`). One in 16 is picked by a hash [R], which would make chance the cause.

## b. The count: steep ground and hard over soft
Whole worlds of 24 x 24 km, still rivers, ice on, stored 5 m ground, the same the export writes. "Hilly" = a whole 1 km square of land with 100 m of relief or more and layered rock in at least half of it. A place = one contact, 15 m long or more.

| Away from water [M] | Seed 42 | Seed 7 | Seed 1234 |
|---|---|---|---|
| Land away from water; hilly squares | 501 km2; 409 | 466 km2; 376 | 335 km2; 276 |
| Ground of 45 degrees or more, over 10 m | 15.5 % | 5.6 % | 1.7 % |
| Ground of 60 degrees or more | 2.05 % | 0.14 % | 0.07 % |
| The same near water, km2 | 0.48 | 0.03 | 0.00 |
| Hard (4 m) over soft (3 m) at 45 degrees or more: places per hilly square | 32 | 28 | 8.8 |
| The same within 5 m of a face over 60 degrees and 2 m high | 11 | 11 | 1.9 |
| ... soft bed 3 to 8 m, on a hard floor (at 45 degrees) | 2.3 | 2.8 | 0.83 |
| **... and dipping out: places per hilly square** | **0.87** | **1.03** | **0.20** |
| hilly squares that have at least one | 77 of 409 | 104 of 376 | 31 of 276 |

**Checked by other code:** a Python reader of every seventh row gives 15.45 and 2.04 % for seed 42's 45 and 60 degrees. Along lines through nine places, sites 1 to 3 and the control among them, the exported ground agrees with the stored to 0.3 m. At all four of those the export has limestone on thin shale on sandstone.

**But these are slopes, not cliffs:**
- On seed 7 the ground over 60 degrees is 93 % layered, yet 96 % of it is steeper than the 10 m pass says its beds can stand [M]. At 9990 6645 (seed 42) shale falls 30 m over 16 m, about 62 degrees [M]. Real shale would not stand like that.
- Under 2 % of the ground over 60 degrees reaches 70 [M]. Heights 5 m apart can't hold an upright wall.
- On seeds 42 and 1234 most ground over 60 degrees (91 and 77 %) is massive rock without beds [M]. It can't have these shelters.

**Which pass makes the steep ground [M]:** the two river passes at 50 and 25 m. Seed 7, ground over 45 degrees after each layer, read over 20 m: 0.02 % after the ice, 0.4 % at 100 m, 4.4 % at 50 m, 6.1 % at 25 m; then the 10 m passes and weathering bring it to 5.1 %. On seed 42 much is there before them (2.9 % after the ice). Shale that stands too steep is a fault of its own and not cured here: **its own issue, #6833.** Its cure comes after this trial, and then the count in b is run again: soft beds would lie back and hard ones stand up, so there would be real steps, but other places over 45 degrees.

## c. Size: what the rock gives
**All places with a hard floor have a limestone roof** [M, from the bed table: of the contacts over 3 to 8 m of soft rock, 68 are limestone, 0 sandstone].

The support rule: reach x reach = 7 m x (hardness / 650)^2 x bed thickness, **with at most 4 m of bed counted** [R].

| Roof | Today's most | Bed for 5 m deep | Bed for 8 m deep |
|---|---|---|---|
| Sandstone 650 | 5.3 m | 3.6 m | 9.1 m |
| **Limestone 550** | **4.5 m** | **5.0 m** | **12.8 m** |
| Weak beds 350 | 2.9 m | 12.3 m | 31.5 m |

- **So what carries 8 m is a thick bed**, once the 4 m limit goes. The limit was chosen, not derived. In the bed table, 53 of the 62 limestone roofs of 4 m or more have 5 m, 21 have 13 m.
- Proposal: **count the bed's real thickness, for this pass only.** The river trial keeps its 4 m, so its results stay.
- **The front edge breaks back first.** On a 50-degree slope the bed is a wedge, thin in front. For a 5 m roof the shale has to go back about 9 m, and about 4 m of the edge falls, leaving a face about 5 m high. For 8 m deep: 18 to 19 m back [E]. So 5 to 6 m is what ordinary places give; **8 m only where a thick bed stands steeper, as an exception and not as a line.**
- This sum is hopeful: for the thick bed of the 2D trial it gives about 2.5 m, the trial gave 1.0 [E against R].
- **Strength.** 9 m is 2.4 times the wall step's 3.75 m. The wall step halves its attack every 2 m inwards, so it would need 8 times its work [E]. Seepage comes out at the back wall, however deep, so it is not weakened by depth. That is the new part of the rule, and the reason is the water's way, not the wanted size.
- **Clear height:** mostly 5 to 6 m of shale, so 3 m at the lip is likely, and no more than the bed.
- **Length:** middle 27 to 39 m; 15 m is easy.
- **Floor:** the top of the hard bed, as tilted as the beds. Up to about 100 permille one can build; over that it is reported as unfit. How many places stay under it was not counted.

## d. How many
- About one per hilly km2 comes out by itself on seeds 42 and 7, one per 5 km2 on seed 1234. **Your starting value fits; nothing is thinned out or added to reach it.**
- **They come in groups:** 11 to 28 % of the hilly squares have any. Where the bed crops out there are several, elsewhere none. That is how rock does it, and better than an even spread.
- These are places that open, not finished shelters. Some will stay short or shallow [I].
- None in plains: the 45 degrees see to that.
- Without rules 3 and 4 it would be 9 to 32 per hilly km2: every hillside, and 28 to 44 times the time and storage.
- The Cliffs-and-canyons slider (#999) can later move the dip limit. Not in the trial.

## e. Cost [E]
- **Places:** 0.75, 0.84 and 0.16 per km2 of land away from water [M]. A place is about 60 m of face with its ends.
- **Time:** at the river trial's line of 20 s per km, about 1.2 s of one thread per place, so **about 1 s per km2**. The river trial took 14 to 30 s per km on a loaded machine [M]; this cut is deeper, so 2 s is possible. Finding the places was not timed.
- **Against the 5 minutes:** the limit is the time until play. 10 km2 round the start cost 10 to 20 s of one thread. The rest is done per region in the background before the player gets there, same bits in any order.
- **Whole planet, upper bound:** about 19,800 km2 (from the 26 minutes in decisions.md), all counted as land, 0.6 places per km2: 12,000 places, 4 to 7 hours of one thread, never needed at once.
- **Storage:** at the line of 1.5 MB per km about 0.09 MB per place, **at most about 1.1 GB per planet**, on top of 2 to 4 GB for rivers. The river trial measured a third of its line or less.
- **Rock detail takes no storage:** it is worked out in the game, not stored (user, 12-31). So the sum is 2 to 4 GB for rivers and at most about 1.1 GB here, **3 to 5 GB: within the 5 to 10 GB allowed** [E]. (Corrected; this page first counted a rough 8 GB for it.)

## f. The trial
**Step 1, 2D first:** the rule on one cross-section per site (`rock3d_wall.py`). If the roof stays under 5 m on two of three, stop and report. Only then step 2, one 3D run, one constant set, nothing tuned after it.

Sites picked from the count, by bed, dip and length; no picture was looked at:

| Site | Where | Why | Slope, roof bed, shale, dip out, water [M] |
|---|---|---|---|
| **1 thick bed** | seed 42, 9155 7970 | the normal good case | 55 degrees, 30 m, 5 m, 33 permille, 691 m |
| **2 thin bed** | seed 7, 5720 15655 | just enough bed; may miss | 51 degrees, 6 m, 5 m, 37 permille, 409 m |
| **3 gentle beds** | seed 1234, 18160 18455 | the seed with few cliffs; dip near the limit | 49 degrees, 21 m, 5 m, 13 permille, 395 m |
| Control | seed 42, 12180 8580 | the same beds, dipping into the hill | 51 degrees, 30 m, 5 m, -53 permille, 203 m |

| Line | Pass |
|---|---|
| Shelter, per site | 1 or more: 5 m deep, 3 m clear at the lip, 15 m long **where it is 5 m deep** |
| Floor | a piece of 4 x 6 m under the roof, no steeper than 100 permille, no step over 0.25 m |
| Face above the roof | 3 m or more upright in hard rock, strict measure of the rock page |
| Control site; no seepage; all rock 650 | no cut at all; no cut at all; no roof over 1.5 m |
| Floating pieces; same bytes over threads and tilings; switch off | 0; same; same bits |
| Seam at the rim; stripes | 0.25 m; the river page's 0.03 m |
| Ends of the shelter | no jump over 2 m along the face per metre |
| Time and size | 20 s per km on a quiet machine; 1.5 MB per km |

- **Reported, no line:** depth over 5 m, scree and where it stops, how much roof edge fell.
- **Expected trouble:** the river run missed stripes, edge step and jumps. The same cells are used here, so they may be missed again. On these slopes scree runs far; the trial's 76 m tile halo may be too small.
- **Pictures:** per site before and after from the same place, near with the 2 m pole, from 50 m, and from inside looking out; for one site a small house of 4 x 6 x 3 m under the roof. **The user judges the pictures.**

## g. The 2D sums: rule and constants
**Written and pushed before the first sum.** Known beforehand: the sites' ground, beds, slopes and dips (the table in f). No wear had been worked out. Code: `rock3d_seep.py`, on the wall step's sections and its support and scree code.

**Strength = four parts multiplied; each runs in a straight line, none switches:**

| Part | 0 at | Whole from | Why there |
|---|---|---|---|
| Soft bed's thickness | 3 m and 8 m | 5 to 6 m | 2 m of run on both sides |
| Dip out of the hill | 10 permille | 20 | the 10 are the doubt about which way the water goes; at 20 it is out of doubt |
| Slope, steepest 10 m with the contact in it | 1000 permille (45 degrees) | 1200 (50) | the next step of the count |
| Distance to water | 50 m | 100 m | the same width again; all sites are past it |

- The rule's other limit, 4 m of hard rock over the place 5 m in, is **gone as a switch**: the support rule does that.
- No part for how much water the bed gathers. It is not needed here, and it would be one more free number.

**Wear:** every wet side face of that soft bed goes back 1125 mm x strength a round in shale, 8 rounds, the same at every depth: 9 m at whole strength. **The 9 m come from the wanted 5 m roof (section c), not from nature.** Harder rock in the bed wears less, by the old w. Nothing else wears: no dry weathering, no river.

**Support:** the old formula; the thickness is the bed's rock standing in that column at that moment, without the 4 m limit for hard rock. At the lip that is the thin wedge.

**Loose rock:** worn shale is mud and leaves with the water. What breaks becomes scree by the wall step's rule (700 permille). Check, not the rule: worn shale stays as scree.

**Which limit sets the depth:** the same sum with 16 rounds. 1 m more or better: seepage set it. Less: support did.

**Lines:** 5 m deep with 3 m clear at the lip, in cells of 0.5 m. **Under 5 m on two of the three sites: stop.** Control site and "no seepage": no cut. All rock 650: no roof over 1.5 m. Checks that decide nothing: whole strength, a roof that never breaks, cells of 0.25 m.

**Expected [E]:** site 1 just over 5 m. Site 2 about 5 m, either side of the line. **Site 3 misses:** its dip of 13 permille gives 0.3 of the strength, so 2 to 3 m of shale go back.

### Result (2D [E]; rule and constants as written above, not touched)
**STOP: two of three sites stay under 5 m. No 3D run.**

| Site | Strength | Shale back | **Roof, 3 m clear** | If nothing broke | Limit by the rule above | Line |
|---|---|---|---|---|---|---|
| 1 thick bed | 1.00 | 9.0 m | **5.0 m** (3.8 clear) | 8.0 m | support | met, just |
| 2 thin bed | 0.95 | 8.5 m | **4.0 m** (3.5) | 7.5 m | support | missed |
| 3 gentle beds | 0.61 | 5.5 m | **3.5 m** (3.0) | 5.0 m | support | missed |
| Control | 1.00, **not 0** | 4.5 m | none (4.0 at 1 m clear) | 8.0 m | support | **not a control** |

- **Support sets the depth at all three:** the thin lip breaks off and takes 3.0, 3.5 and 1.5 m. At site 3 seepage is close behind: even unbroken it gives only 5.0 m.
- **More water does not help.** With 16 rounds no site keeps a roof with 1 m clear. More of the edge falls (15 to 20 m2 of rock in all) and lies in the mouth, because the floor is nearly flat.
- **Site 1 is not safe either:** in cells of 0.25 m its mouth has less than 1 m clear. Site 2 gives 3.8 m there; site 3 3.2 m, with 2.8 m clear.
- **No floor to build on:** under the roofs it rises or falls by 830 to 1000 permille over 2 m, against 100 allowed. Read up to the lip, so broken rock and the shale it covers count.
- **The mud rule carries the result.** If the worn shale stayed as scree, no site would have a roof with 3 m clear.
- **The control was badly picked.** The count's -53 permille is a mean over a bent face; along it the dip runs from -86 to +59, and at the section it is +24. So the rule opened there as written, and "no cut where the beds dip in" is **not tested**. At site 1 the dip runs from 3 to 51, so the shelter would fade out along the face.
- Passed: no seepage, no cut; all rock 650, no roof; floating 0. Upright hard face 7.0, 3.5 and 3.0 m (before: 1.0 m at most).
- **Two runs.** The first also wore and read the far side of the valley. Corrected in the code; the three roofs are the same in both.

## h. The same sums on benched ground
**Written and pushed before the first of these sums** (order: board 17419). Question: would #6833 (soft beds lie back, hard beds stand) give the roof a thicker lip? Only the ground is changed, by hand; rule, support and constants of section g are untouched. Code: `rock3d_bench.py`. Known beforehand: the shaped sections in the table below; nothing worn.

**The two angles.** What the 10 m river passes let a bed stand is 450 + 1.6 x hardness permille (`layers_course.h`, `moving_river.h`), the same figure as in #6833: **shale 690 permille (35 degrees), limestone 1330 (53 degrees).** The slope pass `slopes10` has lower figures, 200 and 1000 (11 and 45 degrees); not used.

**How steep 5 m heights can be.** Between two heights 5 m apart the ground rises by at most the step between them: a 6 m bed gives 50 degrees on average (about 61 at its steepest point, by the curve between heights), a 21 m bed 77, if the whole bed falls between two heights. Upright is impossible. The upright faces below, 2.7 to 6.4 m high, would be 28 to 52 degrees on average. So the second variant can only come from the 3D part.

**The shapes.** The soft bed's foot stays where it is; from there 690 permille up to the contact. Only cut, nothing filled. Below the foot nothing moves.
- **Benched:** from the contact up at the hard bed's own 1330 until the old ground is met. At site 1 the old ground is steeper than that (1588), so it is not met within the bed; a step of 5.3 m is left at the bed's top, 30 m up. It touches nothing read here.
- **Upright:** from the contact straight up to the old ground.

| Site | Shale runs | Slope the rule reads: smooth, benched, upright | Strength: smooth, benched, upright | Upright face |
|---|---|---|---|---|
| 1 | 7.5 m | 1588, 1330, 2067 | 1.00, 1.00, 1.00 | 6.4 m |
| 2 | 8.0 m | 1190, **975**, 1149 | 0.95, **0.00**, 0.75 | 3.5 m |
| 3 | 9.0 m | 1208, 1316, 1316 | 0.61, 0.61, 0.61 | 2.7 m |
| Control, new | 7.0 m | 1259, 1330, 1393 | 0, 0, 0 | 2.0 m |

- **Site 2 closes on benched ground:** the rule asks for 1000 permille over 10 m, and shale lying back makes the slope gentler. The rule is not changed for it; a check with the smooth ground's strength shows what that costs, and decides nothing.
- **Control:** seed 42, 12185 8610. The beds dip **in** by 68 permille at the section itself, and by 16 to 86 at the places along the contact on that side. Checked with the rule's own code before the sum.

**Read:** roof at 3 m clear in cells of 0.5 and 0.25 m; the floor as before, and with the fallen lip taken away; the longest piece fit to build on (100 permille over 2 m, no step over 0.25 m); how much fallen rock lies there. The smooth ground runs along and must give section g's figures.

**Line:** two of the three sites at 5 m or more in both cell sizes, for either variant. Then #6833 (or the 3D walls) comes first and #6802 follows with a new count. Otherwise #6833 is cured for its own sake and #6802 needs another cause.

**Expected [E]: neither variant passes.**
- **Benched is no better than smooth.** 1330 is hardly steeper than sites 2 and 3 are now and less steep than site 1, so the lip stays a wedge and about as much falls (4 m at site 1). And shale lying back fills the mouth: its foot is 7 to 9 m out, so under the lip it leaves about 3 m clear at site 1 and 2 m at site 3, before fallen rock. Site 2: no cut.
- **Upright gives the thicker lip:** about 7, 5 and 4.5 m deep. But 3 m clear holds only if little rock lies in the mouth: about 4.6 m clear at site 1 and 3.1 at site 2 before fallen rock. Site 1 either side of the line, sites 2 and 3 missed.

### Result (2D [E]; commit 919734a7d, run once, nothing changed after it)
**No floor to build on, even with the fallen lip taken away:** still 450 to 1190 permille at its steepest under the roof, against 100 allowed. The longest fit piece is 2.5 m; 4 m is asked.

**Neither variant passes: no site has 5 m at 3 m clear in both cell sizes.** So #6833 is cured for its own sake, and #6802 needs another cause.

Roof depth at 3 m clear, cells of 0.5 / 0.25 m:

| Site | Smooth | **Benched** | **Upright** | Upright, fallen lip taken away |
|---|---|---|---|---|
| 1 | 5.0 / 0 m | **0 / 0** | **0 / 0** | 7.0 / 6.5 m |
| 2 | 4.0 / 3.8 | **0 / 0** (rule closed) | **0 / 0** | 3.5 / 5.0 |
| 3 | 3.5 / 0 | **0 / 0** | **0 / 0** | 0 / 4.0 |
| Control, dips in | no cut | no cut | no cut | no cut |

Floor and fallen rock, same order:

| Site, ground | Floor steepest over 2 m, as before | The same without the fallen lip | Longest fit piece | Fallen rock lying | Of it under the roof | Highest |
|---|---|---|---|---|---|---|
| 1 benched | 375 / 573 permille | 446 / 1188 | 2.0 / 2.0 m | 7.5 / 20.8 m2 | 0.8 / 3.3 m2 | 3.0 / 6.2 m |
| 1 upright | 625 / 875 | 708 / 1188 | 2.5 / 1.8 | 5.5 / 21.6 | 1.2 / 4.9 | 5.0 / 5.0 |
| 2 upright | 950 / 688 | 950 / 688 | 1.5 / 2.0 | 7.8 / 5.1 | 0.0 / 0.8 | 2.0 / 4.0 |
| 3 benched | 500 / 688 | 500 / 833 | 2.0 / 1.8 | 1.8 / 3.5 | 0.2 / 1.4 | 1.0 / 2.0 |
| 3 upright | 696 / 708 | 696 / 833 | 1.5 / 2.0 | 3.2 / 4.4 | 0.0 / 0.9 | 3.0 / 3.8 |

- **Why the floor stays steep:** the rule takes the same depth from every height of the shale, so its face only moves back and keeps its slope. Under the roof lies a shale slope, not the hard bed. Laying the shale back makes that worse: its foot starts 7 to 9 m out, and the wear only just brings it to the lip. The hard bed below is tilted by 16 to 27 permille and would do, if the shale were gone.
- **The thicker lip works, but only at site 1:** there the upright face gives 6.5 to 7 m of roof once the fallen rock is away. Sites 2 and 3 do not reach 5 m in both cell sizes even then.
- **Fallen rock shuts the mouth** in all upright sections. Partly the scree rule's doing: a narrow pile up to 5 m high stands right under the lip, because scree moves only where it finds 2 m of free way. Real rock would spread. The column "taken away" shows the verdict does not hang on it.
- **Site 2, benched:** with the smooth ground's strength still 0 / 0 m; without the fallen rock 0 / 4.5. The closed rule is not what fails it.
- **Control:** now real. No cut on any of the three grounds. At whole strength the same section would be cut (shale 5.5 to 9 m back), so it is the dip that holds it.
- **Smooth ground gives section g's figures again.**
- **Against the expectation:** the verdict came as written. Benched at site 1 is worse than expected: the fallen lip covers the shale early and stops the wear (4.5 m back instead of 9, in cells of 0.5 m). Upright at site 3 is shallower too.

### Two other causes, for the Planner (no sum made)
What the sums ask of a cause: the soft rock must go **right down to a flat floor**, the **fallen rock must be carried off**, and the roof must be **thick at its front edge**.

**A. An old river bank, now dry (my pick).** A river cut under the bank, then moved away or cut down; the shelter stays beside its old bed or on a terrace.
- *For it:* the river levels the floor and carries the fallen rock off; that is the part missing here. The rule is there: in 3D the gorge has three roofs of 17 to 35 m length. The stack's moving river leaves old beds and terraces as real history [R: `moving_river.h`], so no place is picked by chance.
- *Against it:* only in valleys, and many places may lie within 50 m of today's water. Young terraces may be covered by slope rock. The river rule's own faults (edges, jumps) come along.
- *First to find out:* how many old banks with hard over soft rock lie more than 50 m from water, per hilly km2, and whether the river's old level and place can be read from stored fields.

**B. An alcove in the thick hard bed itself.** Water sinks through the hard bed, is stopped by the shale, and loosens the lowest metres of the **hard** bed grain by grain. The roof is an arch inside a thick bed. Known from large cliff alcoves in sandstone (general knowledge, no source looked up).
- *For it:* the floor is the shale's top, a bed surface as flat as the beds (16 to 27 permille at the three sites). Loose grains wash away. It lies away from water, and most roof beds are thick.
- *Against it:* it needs an upright wall first: on a 53-degree slope the lip is the same thin wedge. So it waits for walls from the 3D part. The hard rock must wear as fast as shale does here, which is a new free number. The front edge still falls in blocks. Our places have limestone, not sandstone, over the shale.
- *First to find out:* whether upright walls of 8 m or more in thick beds will exist at all after #6833 and the 3D walls.

## Decisions
The Planner said yes to all five (board 17381), with conditions; they are worked into section g.

1. **Cause and where it opens** (a): seepage with the four conditions. Recommended: yes.
2. **Support:** count the bed's real thickness here instead of 4 m at most. Recommended: yes. Without it no hard-floored place reaches 5 m, and the size would have to drop to 4 m.
3. **Size:** 5 m as the line, 8 m only as an exception. Recommended: yes.
4. **Order:** 2D sums first, then your word, then one 3D run. Recommended: yes.
5. **Shale standing at 60 degrees:** its own issue, not part of this. Recommended: yes.

**Files:** counts in `src/engine/stack/rock3d_dry.h` and `rock3d_dry.py` (they change no ground), run by the test `Rock3dDry.Count`. Broken zones along faults are left out, and streams under 1 km2 are not seen as water.

## i. Old river banks, now dry: size, floor and data (read only)
Planner's order (board 17595). No sum, no run, no bake code, no world count. Read: the stored bricks of river run 2 (gorge, bend; 5ce8bff11) and the code. Script: `tmp/oldbank/size.py` and `floor.py` in the lane folder. It finds the run's own roofs again (gorge 4.0 m / 34 m, 3.0 / 19, 4.0 / 16; bend 2.3 / 3). Marks as above.

**a. Size and floor: FAIL.** The line is a roof 5 m deep at 3 m clear, at least 15 m long, with a floor fit to build on.

| [M] | Gorge | Bend |
|---|---|---|
| Deepest roof at 3 m clear | **4.0 m** (one roof of three; the other two have none) | **none** |
| Longest stretch 5 m deep | **0 m** | 0 m |
| At 3 m clear, longest stretch 4 / 2 m deep | 3 / 3 m | 0 / 0 m |
| At 1 m clear, longest stretch 4 / 3 / 2 m deep | 3 / 24 / 34 m | 0 / 0 / 3 m |

| Floor under the roofs (columns with 1 m clear) [M] | Gorge | Bend |
|---|---|---|
| Area | 235 m2, 67 columns of it under water | 73 columns, all over 1 m above the water |
| Slope over 2 m, middle; 90 % (limit 100 permille) | 596; 771 | not read: no column has 2 m of roofed floor both ways |
| Share at 100 permille or less | 3 % | - |
| Longest straight piece fit to build on | 2.5 m | none |
| Places for 4 x 6 m | 0 | 0 |

- **Fallen rock counted or not: the same figures.** No stored block lies in a roofed column (gorge has 676 block samples elsewhere, bend none). The river rule carries off what comes to rest under flood level within 40 m [R: `rock3d_bricks.h` `lay()`].
- **The worn bench itself is level and large** (gorge 566 m2, 4 x 6 m fits; bend 347 m2, 22 m long but too narrow), but it lies in front of the roofs: only 53 m2 of it is under one in the gorge.
- So the river does not make the size beside water, and old banks of this rule will not either.

**What sets the depth.**
- **Time at one level** first: 8 rounds, at most 1000 mm a round before the rock's weakness [R: `rock3d_river.h`]. The rock page's 2D slice says the same: "The cap and f hold it at 4.0 m in 8 rounds" [R].
- **Support** is close above: sandstone holds 5.3 m, limestone 4.5 m, with at most 4 m of bed counted [R]. So 5 m is possible only under sandstone 3.6 m thick or more. It does act (gorge: 1,358 cells broke) [R, log]. Which of the two bounds the 4.0 m roofs is not separated; that needs a run [I].
- **The 10 m ramp** is on the dry wear only. It does not set the gorge's depth: run 1, without it, had 4.0 m too [R]. It did cost the bend (3.0 to 2.3 m) [R].

**b. Is there data on where a river ran earlier: NO.**
- The default stack draws today's river only. `course10` "only lowers", no terrace or oxbow (`layers_course.h:8`), and its `still` output is 0 (`:297`, `:308`). `fine10` runs with `river = 0` (`fine_erosion.h:95`) and puts out height, loose, flow (`:1669`). `rivers25` puts out today's `down` tree and no older heights (`layers_rivers.h:302`). `weather5`: height, wear (`layers_weather.h:56`) [R].
- The moving river (`river=1` or `2`, off by default) does know it while it runs: `was` (once under the channel), `sed`, `shut` (step it was left) (`moving_river.h:91-94`, `:416`, `:427`). **No height of that time is kept.** `was`, `shut`, `near` are written only as debug files (`fine_erosion.h:1253-1261`); `MovedReach`, which later layers read, has none of them (`moved_reach.h:14-19`). The track file holds x and y only (`moving_river.h:862`) [R].
- **Smallest honest source:** that same river's own record, a cut-off bend or a left bed one can see. To add: the bed's level where `was` is set (`moving_river.h:427`), raised with the uplift, and passed on with `was` and `shut` to the layers after it. Level 2 bytes, step 1 byte per 10 m node left: **about 1 to 4 MB per 24 x 24 km world** [E: 240 to 400 km of river, 100 to 300 m swept, before compression].
- **The price is not the storage.** It needs `river=2` on, which changes the valleys' ground; reaches under 60 nodes of 25 m do not move at all (`reaches.h:72`) [R]. Run time and the change in the ground were not measured here. Left beds also get silted up again, so a left bank may be buried [I].
- Without that switch nothing visible says where the river ran, and a place picked without it would be chance.

**Stopped here.** No world count: a failed.

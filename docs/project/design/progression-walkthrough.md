# Progression walkthrough: player minutes, bare hands to the first EBF (#1694)

State: design note, report-only. Area: progression. Written 2026-12-17 from resources/data (tiers.txt, research.txt, machine_recipes.txt, recipes.txt, gather.txt, multiblocks.txt), docs/project/design/progression-ladder.md and docs/notes/decisions.md. Step 1 measurements: #2870 (`--test-progression`, build/walkthrough.csv, not committed to the repo), bare hands to the first working LV machine; #1694 steps 2-3 (tier 5 and the EBF) are estimates from the same data. Every GUESS is marked.

## Method

Each player action carries a charge (the #1694 design, accepted 2026-11-23; all charges GUESS, tune after playtests): gather.txt seconds per raw item, 2 s a hand craft, 3 s a placement, 20 s a trip. Machine time (smelting, lab units, the 5-minute press run) overlaps and is not charged. Walking is not charged, as in step 1. The tier 0-4 rows are the scripted step-1 values; the tier 5 and EBF rows estimate the critical path only: no exploration, no side lines, solo, no team division.

## Unverified

Unverified: the step-1 scripted values are not reproducible from the repo - build/walkthrough.csv is not committed, and #2869 (open, recorded in progression-ladder.md) has --test-progression failing at the kiln step - so T1's 41 player minutes, and with them the T0-T4 scripted rows, are unverified.

## The table

Player time only (the Method's charges); machine time overlaps.

| Step | Inputs (critical path) | Player min | Assumptions |
|---|---|---|---|
| T0 Primitive: stone pick, campfire, fired crucible | 2 logs, 2 fibre, 12 stone, clay | 60 | scripted (#2870) |
| T1 Bronze: kiln, mould, cast pick head, anvil, bronze pickaxe | 6 copper, 2 tin, 8+ bronze ingots | 41 | scripted; unverified (#2869) |
| T2 Iron and rotation: bloomery, 4 blooms, press on a windmill | 4+ iron ore, charcoal | 1 | scripted; the 5-min press run overlaps |
| T3 Steam and steel: boiler, engine, coke oven, blast furnace, vacuum tube, steam lab; milestone 50 steel plates, 20 gears, 10 tubes, a find | 50+ steel plates, 2 coke, 2 glass, 4 wire | 14.5 | scripted; lab units overlap |
| T4 LV: circuit, hull, generator, electric furnace, macerator, assembler; milestone 40 circuits, 100 cable | 40 circuits, 100 cable | 3 | scripted |
| T5a MV research: 6 core nodes, 250 units of 20 s, 3 pack kinds | mv_pack 2 = 2 circuits, steel plate, 3 crushed ore | 10 GUESS | lab time overlaps; packs hand-crafted first, then the LV assembler |
| T5b Ore line: ore washer (with water pump) and centrifuge placed and fed | 40 copper ore | 10 GUESS | machine crafts overlap |
| T5c Gold and aluminium for the milestone (20 gold, 50 aluminium plates): gold off 80 purified copper; 100 bauxite dust electrolysed to 50 ingots, pressed to plates | 40 copper, 50 bauxite ore (bauxite 9 s each, ~7.5 min gathering) | 35 GUESS | gather.txt charges; machines overlap |
| T5d Hydrogen, polyethylene, MV generator, MV assembler | 2 water, 1 coal, 2 hydrogen | 10 GUESS | electrolyzer 100 s, reactor 200 s overlap |
| T5e Milestone close: 60 plates or 20 MV packs a minute for 10 min; volcanic vent find | the T5 setup running | 25 GUESS | the run overlaps; walking not charged |
| EBF: the first electric blast furnace multiblock (design stage; not in multiblocks.txt, bug #3005) | ~40 parts: controller, steel casings, energy and item hatches (large_macerator scale) | 20 GUESS | 3 s a placement; part crafts and steel supply overlap |
| Total | | ~230 (~3.8 h) | vs decisions.md: T0-T4 cumulative 42 h; first EBF 45-50 h |

## Where automation pays off and where grind creeps in

- Automation payback (first machine under 10 player minutes): the mechanical press at T2 - the scripted T2 is 1 player minute because the 5-minute press run overlaps; hammering the 4 blooms at the anvil instead costs several minutes (GUESS). At T4-T5 the macerator x1.5 and the washer/centrifuge line pay back in ore per minute gathered.
- Grind (flag: over 300 hand-gathered items, or 50% over budget): the T5 aluminium line alone hand-gathers about 90 ore (50 bauxite, 40 copper); with T0-T4 the cumulative count at the EBF is estimated ~350-450 (GUESS), over the 300 flag. Mitigations in the data: the T3 and T4 LV borehole rigs automate raw ore. The 300-item flag stays (decisions.md 2026-12-10).

## Disagreements with decided values (report-only; no value changed)

- The old cumulative budget (T0 10 ... first EBF 420 min, progression-ladder.md) was superseded 2026-12-10: the first EBF at about 45-50 h (decisions.md "Game scope: routes, pillars and length"). This walkthrough's ~230 player minutes (~3.8 h) is not a contradiction of that ruling: it charges critical-path player actions only, no trips, no side content, solo; the 45-50 h is full tier time including exploration and building.
- The per-tier hours (T0-T6 3/7/9/11/12/13/15, cumulative 3/10/19/30/42/55/70) likewise sit far above the scripted step values (T0-T4 total ~120 min); the scripted path is a lower bound, not a pacing target.
- The EBF has no data rows: it is not in multiblocks.txt or machines.txt (machines-and-logistics.md, bug #3005), and its design page says stainless and tungsten steel move there (T6-T7 alloys) while the pacing ruling puts the first EBF inside T5. The last table row is a pure estimate; re-estimate it from the real part list when the EBF lands in multiblocks.txt.

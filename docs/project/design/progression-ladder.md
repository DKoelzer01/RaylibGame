# Progression ladder, research and the early game

State: Shipped (features.md, 2026-12-08). Area: progression. Flag: RAYLIBGAME_LADDER=0 turns the research gate off.
Tracking: #1271 (ladder tier rewrite), #1030 (research system and tech tree), #1272 (save migration), #1694 (progression
walkthrough). Quests: Shipped, no flag.

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Factory and Progression Design, sections 7 and 9: https://claude.ai/artifact/F68hF9Yd8aXM4J9KLeGPCn
- RaylibGame Plan 2: Early-Game Core (quest book, survival layer): https://claude.ai/artifact/RL22kZ7VBMugAFgGRPS3cE
- Planet-to-Space Progression: Design, section 6 (older): https://claude.ai/artifact/CNVQQ5dit9X7eYvfsMGgZj
- #1271 (ladder change), #1030 (research system), #1694 (progression walkthrough) issue bodies; #1694 comments
- docs/notes/decisions.md, "Materials and progression", "Rulings 2026-11-19 to 2026-11-21", "Rulings 2026-11-23",
  "The `ladder` branch is retired", "Research picks (2026-11-26)", "Rulings 2026-11-24 to 2026-11-26"
- docs/kb/progression (state, ladder-and-migration, research-and-gate) and resources/data/tiers.txt, for build status

## What it is
One progression ladder of eight tiers on the home planet, from bare hands (T0) to the launch to orbit (T7). Tiers 0-2 end
on task milestones that make the player use that tier's system; from tier 3 a research tree gates every new machine and
recipe, paid with research packs made in the factory. Quests guide, research gates, skills never gate. Orbit opens the
space tiers 8-10, which Space designs (Plan 13). The ladder replaced the older gate-item ladder of the Planet-to-Space page.

**Ruling 2026-12-10/11 (decisions.md, "Game scope: routes, pillars and length" and "Tier gates: milestones from any
track"):** this ladder becomes the **tech track** of four (tech, magic, explore+combat, civ). From T1 a tier opens on N
milestones from any tracks (2 a gate in T1-T3, 3 in T4-T6, 4 from T7), team-wide; T0 stays a tech-only tutorial with
its task list. Core research no longer opens a tier: it gates that tier's recipes and machines, and "tier core
researched" is one tech milestone. The tiers.txt milestone lines (deliver, build, find) become tech milestones. When
any route opens a tier, the team gets its lab and pack recipe. Today's gates stay until all four tracks are designed
and playable for a tier (#3663 (tier gates open on N milestones), #3770 (milestone system)). Lines below that say
otherwise describe today's gate.

## Design

### The ladder (source: Factory and Progression 7.2, 7.3)
| Tier | Critical path | Gate to the next | Combat side line | Magic | New resources |
|---|---|---|---|---|---|
| 0 Primitive | stone tools, campfire, crucible | tasks | thrown rock, spear, sling, knapped knife, hide armour | - | - |
| 1 Copper and bronze | kiln, crucible casting in moulds, anvil; hand crank, millstone | tasks | bow, cast bronze heads, bronze armour | - | - |
| 2 Iron and rotation | bloomery, water wheel or windmill, shafts, gears, press, saw, bellows | tasks | crossbow, forged iron weapons and armour | - | saltpetre, sulfur |
| 3 Steam and steel | boiler + steam engine, coke oven, blast furnace, steel, glass, wire, vacuum tube, steam lab | research milestone | muskets, steel gear, shields | first contact (crystal, tome) | gunpowder, blasting charges |
| 4 LV electric | copper cable, dynamo/generator, electric furnace, circuits, macerator x1.5, LV lab, LV assembler | research milestone | rifles, repeaters | research table, aspects, siphons, mana dynamo | - |
| 5 MV | full ore chain with sulfuric acid washing, batteries, electrolysis, aluminium, MV lab | research milestone | energy shield module | alchemy, spells, infusion | - |
| 6 HV | arc furnace, titanium, titanium alloy, advanced circuits, HV lab | research milestone | titanium armour | - | - |
| 7 Rocketry | engines, tanks, rocket fuel, flight computer, cockpit, life support, launch | orbit | solid boosters (optional) | - | - |

- The 8 V steam-electric tier folds into rotation (tier 2). Electricity, cable and voltages start at LV (tier 4); the
  dynamo bridges rotation to EU. Today's old tier 3 (Steel) merges into the new tier 3, so MV stays tier 5.
- Steel stays the best armour through MV.
- Critical path: kiln, crucible and anvil (T1); bloomery, one rotation source and the press (T2); steam engine, steel and
  the lab (T3); LV circuits (T4); the MV chain with gold and sulfuric acid (T5). Research packs and milestones make
  metallurgy, mechanical power, steam and ore processing required.
- Recommended but skippable: the LV macerator, the saw, bellows, blasting charges.
- Combat gear is difficulty-dependent: nothing on peaceful; on normal one tier-appropriate weapon and armour set per two
  tiers. No tier task asks for a weapon.
- Optional side lines: Mechanics (crank, wheel, windmill, gearbox, bellows), Arms (ranged weapons, armour, gunpowder),
  Arcane (magic). Magic never gates tech; it speeds it.
- Ruling 2026-12-11: the Magic column is out of date. Magic is a full route from T1 (first contact at T1, not T3), and
  tech no longer gates magic either (mirror rule: no style's core progression needs another style's machines). See
  magic-crafting.md, "Phase I magic tiers", and decisions.md, "Magic as a full route".
- Ruling 2026-12-11 (#3664 (design phases III-IV), #3665 (tier renumbering and voltages); decisions.md "Phases III-IV:
  milestones, numbering and voltages"): tiers.txt T8-T13 are rewritten to Plan 13's destinations: T7 Rocketry, T8 Orbit
  and Luna, T9 Belt, T10 Tempest and fusion, T11 Ashfall, T12 Frost and Glacies, T13 Cinder, keeping the Plan 3 items
  (anorthite, helium-3, superconductors, fusion reactor) where they fit. One voltage per tier: EV T9, IV T10, LuV T11,
  ZPM T12, UV T13; the fusion reactor moves from EV to IV (T10). Phase III-IV gates need 4 milestones; up to 2
  persistent milestones per track at T7-T9 and 3 at T10-T13 (30-minute hold). Rockets are tech's off-world travel only;
  the other routes have their own (space.md).
- Ruling later 2026-12-11 (#1262 (Plan 13 tracking), #3662 (define what finishes the game); decisions.md "Other
  planets: waves and tier line-up", "The Vigil, phase V"): the tier names above from T10 are superseded. Line-up: T8
  space tutorial (the ring and Luna), T9 the Belt, T10-T12 the first planet wave (six bodies open at T10; one done opens
  T11, a second T12), T13-T14 the late wave (one late body done opens T14, a second T15), T15 the Vigil; the fold drive
  and first jump are an untiered epilogue. **Voltage stays on Terra:** EV..UV come from Terra research, one per tier
  as above, so progression works in any planet order; planets add signature machines, resources and exports.

### Tier 0-2 milestones (source: 7.6; resources/data/tiers.txt)
- T0: stone pick, campfire, a fired clay crucible (tiers.txt: logs, fibre, 4 loose stones, stone pickaxe, 8 stone,
  campfire, fired crucible).
- T1: cast a bronze head in a fired mould, hammer it at the anvil, haft it into a bronze pickaxe; working build: a fired
  kiln smelting while a casting cools. The anvil costs 6 bronze ingots (tiers.txt).
- T2: smelt iron blooms in the bloomery, hammer them into ingots at the anvil, place a mechanical press on a shaft, and
  a water wheel or windmill turning the press under load for 5 minutes (`do wheel_press 300`). The T2 milestone unlocks
  the steam lab and steam pack recipes.
- Tier 0-2 recipes unlock with their tier's milestone. Stone tools, their repair and the tier-0 quest use stone; loose
  stones are picked up with LMB for 1-2 stone.

### Research from tier 3 (source: 7.6 and the second-pass decisions)
- A tiered tree: each tier has core nodes (all required for its milestone) and branch nodes in free order (combat,
  logistics, magic links, efficiency). Every tier 3+ machine and recipe is a node. A milestone only hands over what the
  next tier's research needs to start: the next lab and pack recipe.
- Visibility: the current tier in full; the next tier's nodes show names but not costs; later tiers hidden.
- Packs: one kind per tier from 3 (steam, LV, MV, HV, rocket). A node costs its tier's pack plus every earlier kind
  (e.g. a T5 core node ~40 MV + 40 LV + 40 steam (guess)). The first packs of each tier are hand-craftable, slowly; an
  assembler is the real route. Pack recipes (guess): steam_pack 1 = iron plate, bronze gear, coal; lv_pack 2 = steel
  plate, 2 copper cable, vacuum tube; mv_pack 2 = 2 basic circuits, steel plate, 3 crushed ore; hv_pack 2 = 2
  aluminium plates, gold wire, 2 purified ore; rocket_pack 1 = titanium alloy plate, advanced circuit, rocket fuel.
- Activity XP: mining, building and exploring fill an insight pool worth up to ~25% of a node; never a whole node.
- Labs research in real time; one unit takes one set of packs and the node's seconds; N labs run N units (linear).
  Steam lab on a shaft (any rotation), then LV, MV and HV labs on EU from the previous tier's power. A lab accepts packs
  up to its own tier. Far labs keep researching through the factory summary sim, packs permitting, also with nobody
  online.
- Teams: research is per team, shared like quest books; any member's packs count; joining gets the team's research,
  leaving keeps yours; the server owns the state and sends it to late joiners.
- Branch nodes give content (machines, better recipes, methods, QoL, structures), never a percentage. All % bonuses live
  in the skill tree (#167). Magic keeps its own tome tree, with cross links (`needs tome:<page>`, `needs node:<id>`); no
  core node needs a tome page.
- The gate locks hand recipes, part placement and machine recipes; creative mode and scripted placements are free.
- The stall nudge: one gentle quest-book hint at the blocking node or milestone part when a tier stalls, off with the
  hints setting.

Core and branch nodes per tier (guess lists, source 7.6):
- T3 core: boiler and steam engine; coke oven and blast furnace; wire drawing; vacuum tube; electricity (dynamo).
  Branch: gunpowder and muskets, black-powder charge, chutes and sorting, steam assembler, resonance tuning (needs the
  First Sight tome page), steel armour and shields.
- T4 core: basic circuits, electric furnace, LV hull and generator, batteries. Branch: macerator x1.5 (the macerator is
  core at T4 by the 2026-11-19 ruling), rifles, dynamite, filters and splitters (#1011), overclocking I (#1010), mana
  dynamo and scholar's ward.
- T5 core: sulfuric acid, acid washing, centrifuge, electrolysis, aluminium, MV transformer and batteries. Branch:
  energy shield, TNT quarry charge and detonator, drones, alchemy and insight runes, lab speed I.
- T6 core: good and advanced circuits, arc furnace, titanium, titanium alloy, HV generator, diving gear. Branch:
  titanium armour, overclocking II, sending runes, lab speed II, survey scanner.
- T7 core: sounding rocket, rocket engine, fuel tanks and refining, flight computer, cockpit and life support, launch
  pad. Branch: solid boosters, telescope upgrade, pad automation.

### Tier 3-7 milestones: all four parts, any order
| Tier | Delivery at a lab (consumed) | Working build | Find |
|---|---|---|---|
| 3 | 50 steel plates, 20 gears, 10 vacuum tubes | boiler + steam engine feeding a lab that completes a node | deep coal seam sample |
| 4 | 40 basic circuits, 100 copper cable | 15 basic circuits or 9 LV packs a minute | rare-earth or quartz crystal sample |
| 5 | 50 aluminium plates, 20 gold ingots | 60 aluminium plates or 20 MV packs a minute | volcanic vent sample |
| 6 | 40 titanium plates, 20 advanced circuits | 45 titanium plates or 24 HV packs a minute | sea-floor ilmenite survey (diving gear) |
| 7 | 100 rocket fuel, 20 titanium alloy plates | an assembled, fuelled rocket on its pad | telescope survey of the moon and a sounding rocket to 20+ km |

- Throughput: team scope, machine crafts only, far plots through the summary; a 10-minute rolling mean of at least N a
  minute with no minute under 80% of N. Numbers are the second-pass values (1.5x, 2x, 3x by tier); tune after playtests.
- Finds are non-combat; creature drops and ruin schematics are alternative routes or boosts. A ruin schematic replaces
  a find whose world feature is missing (no volcanoes, no sea).

### Time per tier and the walkthrough (source: 7.4, #1694)
- No fixed time to orbit; content sets the length. Saves record per tier when it opened, when its last task finished,
  and the longest stall. Per-tier time bands: none yet; record and decide later (second pass replaced the 7.4 bands).
- Checks: `--tier-cost` (static critical-path work per tier), `--test-progression` (scripted seconds; ratios are the
  tripwire), `--tier-report <save>` (playtest hours and stalls).
- Walkthrough (#1694): charges each scripted action player time (gather.txt seconds, 2 s a hand craft, 3 s a placement,
  20 s a trip, all guesses), overlaps machine waits, and reports per milestone player minutes, machine minutes, hand
  gathering and crafts (build/walkthrough.csv), automation payback (first machine under 10 minutes) and grind flags
  (over 300 hand-gathered items or 50% over budget). Cumulative budget (guess): T0 10, T1 30, T2 60, T3 120, T4 200,
  T5 300, first EBF 420 minutes. Report-only.
- Ruling 2026-12-10 (decisions.md, "Game scope: routes, pillars and length"): those budgets and "~7 h to the first EBF"
  are superseded. The game is 300 h in five phases (T0-T3 30 h, T4-T6 40 h, T7-T9 80 h, T10-T13 90 h, T14-T15 60 h);
  per-tier hours (GUESS) T0-T6 3/7/9/11/12/13/15, cumulative 3/10/19/30/42/55/70; the first EBF at about 45-50 h. "No
  fixed time to orbit" (2026-11-19) and "no per-tier time bands" no longer hold. The 300-item grind flag stays.
  Phases re-cut 2026-12-11: phase IV is T10-T14, phase V the Vigil alone (T15, about 30-40 h); earlier phases shrink
  to fit, rebalanced in the phase V pass.
- Pacing ruling 2026-12-11 (decisions.md, "Pacing: phase hours, planet pools, length setting", #3664; all GUESS):
  main path 300 h: phase I (T0-T3) 30 h, II (T4-T6) 40 h, III (T7-T9) 60 h, IV (T10-T14, two planet waves plus Terra)
  135 h, V (the Vigil, T15) 35 h. Supersedes the 2026-12-10 split above (III 80, IV 90, V 60 h) and its T7-T15 per-tier
  hours; T0-T6 per tier stand. Each wave is a pool (finish at least 2 to open the next set; each planet about 30 h);
  each planet's export shortens later planets by about 10-20%; a world-creation length setting (short/normal/long,
  about 0.6x/1x/1.5x research and milestone costs) fits the same content into about 180-450 h.

### Save migration (source: 7.7, #1272)
Once per team on load: map the old tier (old 2 maps to new 3 if steel was made, else new 2 with its milestone granted
when a boiler or forge hammer is placed), grant every tier below in full, grant nodes for anything owned or placed in
the mapped tier, and turn removed 8 V machines into a chest holding the machine and its contents. Nothing built locks.

### Early game and quests (source: Plan 2)
- Current Objectives: one main line; the HUD shows the tier name, its tasks (4-6 early, 6-8 later) ticked automatically,
  and a hint line; a Quests tab lists all tiers. Task kinds in tiers.txt: `get`, `place`, `do`, `orbit`, `visit`, and
  from tier 3 `milestone` lines (`deliver`, `build`, `find`).
- The survival layer Plan 2 added around the early tiers: hunger (food bar, ~45 min to empty; foods in foods.txt),
  four passive animal species, farming (tilled soil, crops over ~2 in-game days), the map item, minimap and compass, the
  hand viewmodel, and the environmental suit with module slots (2/4/6).

### What the ladder superseded (Planet-to-Space section 6)
That page had eight tiers gated by one hard material each (crucible, bronze, steel, vacuum tube, circuit, aluminium,
titanium alloy), an 8 V steam tier with forge hammer, alloy smelter and steam macerator, and a 20-40 h (up to 100 h)
pacing budget. Replaced by: task milestones for T0-2 and research from T3 (2026-11-20), rotation instead of 8 V
(2026-11-19), no fixed total time (2026-11-19). Still in force from it: the ore-multiplication chain from LV onward,
physical logistics first, data-driven tiers.

## Decisions
- 2026-11-19 (Factory page 9): no fixed time to orbit, tiers measured and kept from dragging; the 8 V tier folds into
  rotation; bloomery 1:1 plus charcoal, blooms not hammered hot; titanium armour at T6; saltpetre and sulfur for
  gunpowder, muskets at T3. Replaces Planet-to-Space's 20-40 h budget.
- 2026-11-20: eight tiers; T0-2 task milestones; research from T3 with core and branch nodes; packs per tier, hand then
  machine; milestones need research, delivery, working build and find; required vs optional systems; magic keeps its
  tome tree; research per team; Research tab with node graph, lab queue and milestone checklist; the stall nudge; old
  saves migrate.
- 2026-11-20 second pass (supersedes the first where they differ): insight up to ~25% of a node; silhouettes show
  names, not costs; labs linear; offline research continues; branch bonuses are content, never percentages; ruin
  schematic replaces a missing find; diving gear and the sounding rocket are core nodes; throughput targets 1.5x/2x/3x;
  old tier 2 mapped by the steel task; no per-tier time bands yet; research starts after Plan 11 (#667).
- 2026-11-19 to 21: research gates hand recipes, machine placement and machine recipes; removed machines are refunded
  into chests; tiers 8+ follow Plan 13 (8 Orbit+Luna, 9 Belt, 10 Tempest+fusion; Space writes them); the macerator is
  core at T4; T4 adds an LV assembler. Basic circuits stay hand-craftable at T4 (2026-11-22, #1531).
- 2026-11-23 (#1694): ~7 h to the first EBF; player-time charges measured from one 20-minute T1-T2 recording;
  report-only. *(~7 h superseded 2026-12-10: about 45-50 h.)*
- 2026-12-10 (#3661 (record the 2026-12-10 scope rulings)): routes, not a spine; 300 h in five phases; first EBF at
  about 45-50 h; team progress may divide the hours; "no grind" redefined. See decisions.md.
- 2026-12-11 (#3663): tier gates open on N milestones from any track; T0 a tech tutorial; core research gates recipes
  only and is one tech milestone; a newly opened tier hands the team its lab and pack recipe; early milestones latch,
  phase II persistent ones latch after 30 minutes of play held; switch-over only when all four tracks are playable for
  a tier. Deep band (500 m+) opens at T5 (#3789 (thermal regulator recipe is T4)). See decisions.md.
- Later 2026-12-11 (#3664, #3665): T8-T13 named after Plan 13's destinations; one voltage per tier (EV T9 ... UV T13),
  fusion at IV (T10); persistent milestones up to 2/3 per track in phases III/IV; each route its own off-world travel.
  Amends the 2026-11-19 to 21 line below ("Space writes them" stands for the destination content).
- Latest 2026-12-11 (#1262, #3662, #3664): tiers from T10 open by planets done (two waves), T15 the Vigil, the jump
  an untiered epilogue; voltages stay on Terra; phase IV is T10-T14 and phase V the Vigil (about 30-40 h). Activity
  insight (kills, magic study, civ deeds) up to 25% of a node, one cap shared by all boosts (#3666); one ruin cache
  opener per route (#3669); milestone credit to one owning track. See decisions.md.
- Pacing, 2026-12-11 (#3664): 300 h main path as I 30 / II 40 / III 60 / IV 135 / V 35 h; planet waves are pools
  (finish 2, about 30 h each); exports shorten later planets 10-20%; a short/normal/long length setting. All GUESS.
  See decisions.md.
- 2026-11-26: progression state (research, blueprints, map) is team-scoped and sent to late joiners; saves get a name
  palette. Blueprints are team plus personal; a team switch keeps the explored map (#1886).
- 2026-11-28 (#1474): gems come only from natural formations.
- 2026-11-29 (#2381): the `ladder` branch is merged into staging and retired; all work targets staging.
- Plan 2 answers (2026-11-10): hunger only, no thirst; Map item needed for minimap and map, in the starting kit;
  passive animals first; keep the 1 h day; cold raises food drain and heat does slow damage; one main quest line,
  branching later.

## Build status and steps
- Ladder tiers 0-7, research nodes, labs, the gate (on since step L6b), milestones and migration: in staging
  (docs/kb/progression state card, 2026-12-04; `src/space/researchgate.cpp`). #1271, #1030 and #1272 are open as
  umbrella issues.
- Research tab UI: built (`src/space/researchtab.cpp`).
- Factory page step order (statistics, scale, summary, then ladder + research + migration, then finds and gunpowder):
  finds exist as tiers.txt `find` lines; which finds and fallbacks are complete is unknown.
- #1694 walkthrough: step 1 done (#2870, closed): ~120 player minutes to the first LV machine (T0 60, T1 41, T2 1,
  T3 14.5, T4 3; walking not charged). Step 2 (T5) and step 3 (EBF) open.
- #2869 (open): --test-progression fails at the kiln step.

## Open questions
- Per-tier time bands: answered 2026-12-10, phase hours re-cut 2026-12-11 (above; per-tier split GUESS).
- Factory page 7.4 guesses: needs a loading-time counter beside play_time so loads do not read as stalls; not decided.
- Space tiers 8-10 (7.8) are an outline; Plan 13 owns them.

## Not reached
- None of the assigned sources failed. Plan 2's milestone-order embed (a diagram node) was not opened.

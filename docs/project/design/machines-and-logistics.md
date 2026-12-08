# Machines, multiblocks, belts, conduits and power

State: Building (features.md, 2026-12-08). Area: progression. Flag: - (sub-switches RAYLIBGAME_FACTORY_SUMMARY,
RAYLIBGAME_FACTORY_WORKERS, RAYLIBGAME_FACTORY_SLEEP, RAYLIBGAME_FACTORY_OLD). Tracking: #1429 (multiblocks), #1620
(conduits), #1735 (thin belts), #1695 (logistics beyond belts), #1696 (power ladder and fission), #1734 (rotation
machines), #1613 (anvil forging), #1723 (tool assembly window), #997 (distant factory sim). Open per features.md: #2559,
#3063-#3065 (conduit ports), #3001, #3004, #3005 (bugs), #997; waiting on Dewey: #3016 (side shafts).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Factory and Progression Design, sections 0-6 and 8: https://claude.ai/artifact/F68hF9Yd8aXM4J9KLeGPCn
- #1695 (logistics), #1696 (power ladder, plants addendum, fission), #1613 (anvil), #1734 (rotation machines),
  #1723 (assembly window), #1620 (conduits), #1735 (thin belts), #1429 (multiblocks, conduit and sharing addenda),
  #997 (summary sim): issue bodies and the design comments with the user's answers
- docs/notes/decisions.md, "Rulings 2026-11-19 to 2026-11-21", "Rulings 2026-11-22", "Rulings 2026-11-23",
  "Rulings 2026-11-24 to 2026-11-26", 2026-11-27 and 2026-11-28 machine rulings, "Knowledge-card review rulings"
- docs/kb/progression/state.md and the repo (resources/data, src/engine) for build status

## What it is
The factory: machines on build plots, ticked at 20 Hz on their own thread with integer, deterministic logic. Power runs
from muscle and rotation (shafts, Create-style) through steam to EU tiers (LV 32, MV 128, HV 512, EV 2048 V). Items move
by hands, inserters, thin belts and later tubes and a storage network; power and fluids move through conduits on a 1/8
cell sub-grid. Large-scale production moves to multiblocks built from many visible parts. Far plots run a summary sim
that is never above the full sim.

## Design

### Factory core and scale (source: Factory page 0-4, #997)
- Near plots (within 1000 m of the camera or any player) tick every tick. A plot leaving near measures for 60 s, then
  runs in Summary: a monotone integer fixpoint over the plot graph (power share, rotation stress ratio, input and output
  limits, belt budget), at most 64 rounds; rates only fall. Time advances piecewise between buffer events (a chest
  empties or fills, fuel runs out, battery state, windmill table step), at most 32 segments, every 10 s per plot
  (staggered), on save, on coming near and on request.
- Caps per machine = the larger of the 60 s measuring window and the last minute while near; machine slots are buffers,
  so a hand-fed far furnace keeps smelting (both deviations OK'd 2026-11-21). Layout changes while far go back to
  measuring. Formed multiblocks are one machine to the summary (not yet: #1763).
- Oracle (unit test): per item summary <= full and >= 85% of full on steady plots; measured 98.3% (steady chain),
  98.0% (power-limited), 100% (dry chest, hand-fed furnace).
- Production statistics per plot and item in ring buffers (per second, minute, 10 minutes), power and rotation per net,
  time per status per machine kind; the screen shows items, power, rotation, machines, scoped world/plot/team.
- Scale targets: 10,000 machines (most far) under 5 ms average, p99 under 8 ms; 5,000 all near under 5 ms. Measured:
  5,000 near ~1.05 ms on one thread after scale 1; worker pool (one per 4 hardware threads) cut 35-40%. Sleeping
  machines, recipe/accept bitset tables, views only for near plots.
- World inputs while far: water wheels use RiverCurrent on generated rivers, the lowest FlowAt seen on simulated water;
  windmills the gust-free mean wind as an hourly table; pumps full rate on infinite water, capped on a finite pond.

### Mechanical power: rotation (source: Factory page 5, #1734)
- A third net kind: shafts, gears and gearboxes joined face to face, one RPM per section and a stress budget.
- Sources: hand crank, water wheel (river current or simulated flow), windmill (wind at hub height), steam engine on a
  boiler (the tier 3 source), later turbines. Consumers have a minimum speed and stress per RPM.
- Overload slows, never stops: ratio = min(1000, capacity*1000/demand); every consumer runs at nominal x ratio/1000.
  A consumer under its minimum (millstone 16 RPM, guess) shows "Too slow" but still counts toward demand. Gauge shows
  "stress 140% - running at 71%". Dynamo (rotation to 32 V EU) and electric motor bridge to LV.
- Rotation machines: millstone (ore to crushed 1:1, the old steam macerator), saw (planks x1.5), press (bloom to ingot,
  ingot to plate 1:1, the old forge hammer), bellows, lathe, wiremill, steam assembler, plus from #1734: rotary pump
  (20 L/s at 32 RPM, stress 4/RPM, min 8 RPM, pond draining rules of the electric pump), trip hammer (bloom to iron ingot
  in 4 s, never heads, never plates or rods), rotary sieve (gravel to flint and ore nuggets, sand to clay, dirt to seeds
  and fibre; sieve_drops.txt, guess rates), mixer (firebrick mix, mortar, copper dust 3 + tin dust 1 to bronze dust 4
  at equal yield, dough). Drill, bucket elevator and fan later.

### Metallurgy and the anvil (source: Factory page 6, #1613)
- Melting point picks the furnace: kiln (~1100 C: copper, tin, bronze, brick, glass), bloomery (iron ore 1 + charcoal
  1 to bloom 1), blast furnace (steel), electric furnace at LV, electrolysis (aluminium), arc furnace (titanium). No
  ore-to-metal by hand; hand plates stay at 2 ingots per plate.
- Ore split (#996): LV macerator 2 ore to 3 crushed (x1.5); MV washer and centrifuge reach x2 plus byproducts.
- Gunpowder: saltpetre (cave guano, wall crusts), sulfur (volcano crusts, lava tubes), fallbacks coke-oven sulfur (1 per
  8 coal, guess) and a nitre bed; gunpowder 4 = saltpetre 3, sulfur 1, charcoal 1 (guess), mixer in bulk. Blasting
  charges ~3 m (T3), ~5 m dynamite (T4), ~8 m quarry charge (T5), carved over several frames; no chain reactions, a
  detonator fires a placed set. Sulfuric acid at MV feeds washing and batteries.
- Anvil forging: quality 75-130 (Crude < 90, Common 90-109, Fine >= 110, Masterwork >= 125) from tier-gated anvils, a
  smithing skill and a minigame. Workpiece: a 2D 12x8 height grid (0-3 layers) drawn as voxels; an ingot starts 4x3x3
  (36 units), metal conserved. Strokes: flatten (LMB), draw (drag), upset (RMB), punch (Shift+LMB, waste). Item heat is
  the clock; under 40% heat strokes do nothing; reheat in any fire, -2 quality each. Score = match - 0.02 x extra
  strokes - 0.03 x waste - 0.02 x reheats; quality = 75 + 55 x score, capped by anvil and skill. Patterns in
  forge_patterns.txt. Quick forge gives 95 and charges a fixed number of strokes' wear.
- Anvils: stone (copper, soft metals; cap 105), bronze (bronze, iron, nickel, silver; 118), steel (steel, chromium;
  126), tungsten steel (titanium, tungsten; 130). A held hammer of at least the metal's tier is required, each stroke
  costs hammer durability, and a hammer head forges one tier easier than its metal (stone -> bronze -> iron/steel).
- Smithing skill: XP 5 x material tier per head (x1.5 Fine, x2 Masterwork, guess); cap 105 + level to 130 at level 25;
  perks Steady hand, Eye for form, Thrifty smith, Master's touch. Machines make heads at a fixed 100.
- Re-forge at an anvil of the head's tier or better: 1 ingot, wear reset, quality = max(old, new). In multiplayer the
  client sends the stroke list and the server replays it (new ForgeResult message).
- RMB with an item puts it on the anvil (it sits in the world), RMB with an empty hand takes it off.

### Tool assembly window (source: #1723)
One crafting entry per class (Pickaxe, Shovel, Axe, Hoe, Knife, Sword, Greatsword, Spear, Mace) opens a pop-out beside
crafting: head and handle required, binding optional, mods slot hidden until mods exist. A slot takes an owned part or
a material to sub-craft via the planner; unusable materials greyed with what is missing; forged heads only from the
anvil, carrying their quality; live stats preview; a "same again" button. Old per-material tool recipes removed. No
taking apart in the window (disassembler only, to raw materials). Host-checked `MsgAssembleRequest` (protocol number).

### Conduits (source: #1620, #1429 conduit addendum)
- Runs on a 1/8-cell sub-grid: straight, right-angle polylines with an n x n cross-section (1-4); no overlap or
  crossing; meet only end-to-side or end-to-end with the same kind and material. Runs of size 4 (half a cell) are solid,
  thinner ones walk-through. Cost = length x size^2 x material units.
- Cables: capacity volts(material) x size^2 EU/t (1x1 = 1 A ... 4x4 = 16 A). A thin cable limits power (brown-out,
  glow), never burns. Breaker: draw above supply (generation plus battery output) for 1 s trips every source; manual
  reset at any source; 3 trips a minute shows "overloaded". Overvoltage still refused by machines.
- Pipes: one fluid per network (Flush to change), tinted by fluid; flow(material) x size^2 L/t; max temperature by
  material (wood 60, bronze 250, steel 600, stainless 1000, tungsten steel 2500 C, guess); hotter fluid refused.
- Ports on machine faces (face, u v in 1/8 units, kind, max size); existing machines default to ports at every face
  centre. Hatches are parts with ports, the same infrastructure.
- Between plots: poles (wood 32 m, steel 64 m) and overhead wires; loss 5% per 100 m raw LV, 2% MV, 0.8% HV; 0.5% per
  km when stepped up two tiers or more. Transformers one tier step each, 4 A on the high side. No loss inside a plot.
- Placement: start, end, snapped L with a flip key and vertical modifier, live size and cost, red blocked slots, a
  route-around key (A*, 64-unit limit). Saves as `run <id> <kind> <material> <size> <points>`; old cells convert to
  centred 1x1 runs. ConduitEdit message.

### Thin belts (source: #1735)
A belt is a conduit kind: one lane, half a cell wide, 1/8 cell tall with 1/8 open above (a 1/4-cell placement box),
horizontal, on the cell floor. Items spaced at least 16/64 cell; basic speed 6/64 cell per tick (1.875 cells/s, 7.5
items/s); faster tiers about 2x and 4x; the slowest belt sets a network's budget. Side joins merge (side yields).
Gap-encoded storage (O(1) move). Players never ride belts. Multiplayer: clients replay the server's belt sim from load
and take events with per-plot checksums and a resync (protocol 59). Old conveyors auto-convert.

### Logistics beyond belts (source: #1695)
One logistics step per tier: belt speed tiers (T2-T4); item tubes on the conduit sub-grid at LV (sizes 2-4, packets,
shortest path, round-robin ties, filters, overflow waits at the source); storage network at MV (controller, drives with
no type limits, 64k MV / 1M HV items guess, interfaces, terminal, 8 EU/t per drive guess; machines can pull from and
push to it); autocrafting at HV (patterns, crafting processors, "Craft missing" via the planner, hand steps listed);
wireless and cross-plot storage later at EV.

### Power ladder (source: #1696 and its addenda)
- Ladder: T3 steam engine + dynamo, windmill dynamo; LV combustion generator, small solar (1 EU/t full sun, 0 at night,
  3x on the moon, guess), LV battery 100k EU at 64 EU/t; MV pipe-fed steam turbine and liquid combustion generator, MV
  battery box; HV large steam and gas turbines (multiblocks); fission HV-EV; EV fusion (He-3, exists).
- Fuel per item (about 4x per tier): log 1,600, planks 400, charcoal 3,200, coal 8,000, coke 16,000 EU. Batteries
  above LV (guess): MV 1M at 256, HV 10M at 1024, EV 100M at 4096 EU/t.
- Physical plants: 1 HU/t boils 2 L/t of steam; 2 L of steam ~1 EU through a turbine. Heat sources: firebox, liquid or
  gas burner, geothermal tap, solar thermal, fission. Heat pipes (a conduit kind, short runs, ~1%/m loss) and coolant
  loops for distance. Heat exchanger makes low-pressure (150 C) or superheated (500 C) steam. Turbines are rotation
  sources; alternators (80/85/90/95% guess) make EU. Closed-loop condensers by default, optional open loop.
- Liquid and gas fuels by pipe (HU per L, guess): crude 4, fuel oil 16, diesel 32, natural gas 24, hydrogen 20, biogas 8.
- Fission: a multiblock core; rods heat by neighbours; validator classifies a core as inherently safe (passive shedding
  beats full power with no coolant; ~40% output) or active. Active failure: warning at 80%, SCRAM at 90% with control
  rods and power, rod breach past 100%, meltdown to corium past 120% for 10 s, steam explosion crater capped at 12 m.
  Radiation field on a coarse grid, blocked by dense material; four dose bands; Geiger counter, hazmat suit (-90%),
  anti-rad draught, purification ritual. Debris half-life 2 days, corium 30 days. Uranium ~1.5 km deep. Far reactors
  SCRAM unless steady; explosions spare other players' builds by default (server setting).
- Hydro: dams on Water's sim; ~88 EU/t per m3/s per 10 m of head; needs Water APIs for intake/outfall, flow through
  cells, head and a flow limit.

### Multiblocks (source: #1429 and addenda)
- Parts are ordinary plot parts (controller, casings, frames, hatches, animated functional parts) defined in
  multiblocks.txt as layered legends relative to the controller, rotated to 4 facings, one optional stretch layer.
- The controller projects a ghost (wrench or toggle; next layer brighter); the player places parts and forms with a
  wrench or hammer; no auto-build; parts list with "Craft missing" through the planner. Breaking any part unforms.
- Tier = lowest of casings and energy hatch. Up to 4 parallel; stretchable ones add per segment. Throughput, not extra
  metal (one extra byproduct roll for the large ore line). Overclock as single machines (x2 speed for x3 EU per tier).
  No maintenance. Energy hatches tiered; one item and one fluid hatch kind.
- Wall sharing, GTNH-style: any block, hatches included, may serve several structures (controllers never); breaking a
  shared block unforms all users; shared energy hatch shortfall slows all evenly; shared output hatch reserves space at
  recipe start; shared input hatch is one buffer, round-robin per recipe start.
- First six: large tank, large bronze boiler (four boilers, fuel and water hatches, steam out), coke oven battery, EBF
  (stainless and tungsten steel move there), large ore line, distillation tower.

### Tiered machines and components (source: decisions.md)
Every machine gets a variant per tier after its first, each with its own recipe; lower recipes overclock x2 speed for
x3 EU/t per tier step, no cap; non-electric machines serve T1-3. Disassembly is an assembler mode. Components (#1614):
7 shapes (plate, rod, wire, gear, screw, spring, cable), one alloy per tier (brass T3, solder T4, electrum + invar T5,
stainless T6, tungsten steel T7), all hand-craftable at 1.5-2x the machine's metal; yield order magic + tech best, tech =
magic, hand worst; cost budget is report-only. Recipe picker ("Makes") saved per machine.

## Decisions
- 2026-11-19: summary sim switches after 60 s measuring, no margin, oracle enforces <= full; overload slows in
  proportion; 8 V tier folds into rotation; far water wheels use both river and simulated water. 2026-11-20: 5,000-near
  ceiling with parallel plots planned. 2026-11-21: worker pool default 1 until a bench win (later on by default).
- 2026-11-19 to 21: tiered machines (#1427), disassembly yields (same tier 50%, one above 10%, two above 1%; one below
  75%, two below 100%), multiblocks from subcomponents, composed tools; items with data refused by belts and machines
  except the disassembler.
- 2026-11-22: components (#1614); multiblock building, look, size (#1429); conduits all 9 accepted (#1620); anvil all
  8 accepted (#1613).
- 2026-11-23: multiblock 10 recommendations; wall sharing and hatch rules; logistics all 5 (#1695); power ladder plus
  fission, fuels, physical plants, hydro, and the fission failure rules (#1696); anvil interaction and hammer wear;
  thin belts (supersedes "conveyors stay full cells", 2026-11-22); rotation machines all 4 (#1734); assembly window
  (#1723, no taking apart in the window).
- 2026-11-24: belt speed 6/64 cell per tick; hammer head one tier easier (#1812).
- 2026-11-27: trip hammer bloom-only; rotary pump 20 L/s at 32 RPM no longer a guess. 2026-11-28: large boiler is
  #1429 PR 9 (#2260); ruin cache power from a real grid (2000/20000/100000 EU at 8/32/128 EU/t).
- 2026-12-04: y-axis rotation machines (millstone, steam lab, steam assembler) get a side shaft port (#3016).

## Build status and steps
- Summary sim, statistics, scale 1-2, worker pool, sleeping machines: built (#1261, #1207, #1230 closed); formed
  multiblocks in the summary open (#1763).
- Rotation core (#1269 closed, playtest confirmed); trip hammer and mixer (#1976), rotary pump (#2006) closed; rotary
  sieve in machines.txt.
- Multiblocks: multiblocks.txt has large tank, coke oven battery, large macerator, large boiler (#2260 fixed in open
  PR); EBF, ore line and distillation tower not found. Bug #3005 open.
- Conduits: conduit.cpp and conduitnet.cpp exist; conduits.txt has copper cable, iron pipe, basic belt. Ports work
  open: #2559, #3063-#3065. Breaker, poles, transformers: no code found (unknown).
- Belts: PR 1 (#1798), gap encoding (#1890) closed; beltsync (MP) exists and factory.cpp calls the belt sim. The
  state card (2026-12-04) says the old-conveyor conversion is not built; current state unknown.
- Anvil: forge.h (minigame core, grades, Quick forge 95) and the smith's hammer (#1812) built; smithing skill not found
  in skills.txt (unknown).
- Assembly window: no `Composed_Assemble` found in src (likely not built).
- Logistics (#1695) tubes, storage, autocrafting; power (#1696) solar, turbines, fission, hydro: no code found.
- Bugs: #3001, #3004 open.

## Open questions
- #1696 question 2 (turbine -> shaft -> alternator) was taken as accepted, not answered separately; the coordinator was
  to confirm if it matters.
- The user's #1696 hydro note was cut off after "a large scale dam for".
- #997 comment (2026-11-26): plot update groups and ordered wake lists must be decided before cross-plot storage,
  plot-to-plot poles and shared multiblocks (design only).
- #3016 side shaft port: ruled yes 2026-12-04, listed as waiting on Dewey in features.md (what is waiting is unknown).

## Not reached
- Research reports on the deweyserver share cited in #1696, #1735 and #997 comments: not read from here.

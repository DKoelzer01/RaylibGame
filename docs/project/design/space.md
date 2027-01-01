# Space: Plan 13 (tiers 8-15, rockets, stations, Luna, the star)

State: Building (features.md, 2026-12-08: rockets, stations, Luna Building; star body and planets T10+ Building).
Area: space. Flag: RAYLIBGAME_STAR=1 turns on the star as the light source (stage 1; off by default,
`Star_Active()` in src/engine/starmath.cpp); the rest has no flag. Tracking: #1262 (Plan 13 tracking), #1273 (step 1:
the star as a body), #1275 (step 3: stations v2), #1276 (step 4: Luna), #1278-#1284 (steps 5-11).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Plan 13: Space: https://claude.ai/artifact/NaNNSfcfJs6r1an5SFU7m7 (2026-11-21, with its decisions)
- RaylibGame Plan 3: Into Space: https://claude.ai/artifact/XVw45AC6vwYitbdhaeP2xL (2026-11-11; older)
- #1262 and #1273, #1275, #1276, #1278-#1284 issue bodies; comments on #1273, #1275, #1276; #1004 (space decisions)
  body; #1274 (closed)
- docs/notes/decisions.md, ladder lines (tiers 8+ follow Plan 13) and Plan 11 lines (stations as frames)

## What it is
Everything after the factory ladder's launch to orbit (tier 7): the star as a real body, a compact solar system of six
planets and about ten moons, stations, travel between bodies on Plan 11's body frames (#667), and interstellar travel as
the open-ended endgame. Tiers 8-15 continue the ladder, one destination per tier. Bodies are small and close (Terra is
60 km), so trips take minutes, but orbits, gravity and fuel are real.

## Design
Principles: every body is a reason to go (one resource the factory can't get at home, one hazard that needs new gear,
its own look); compressed scale with real physics; the factory follows you (stations and outposts run the same factory;
the summary sim keeps far bases producing; logistics #1011 moves goods); one progression ladder; travel is a skill
(manual flight with good aids first, autopilot at HV and above); multiplayer from day one.

What existed when the plan was written (bodies.txt): Terra (planet, 60 km, day 1 h, 25 km of air), Luna (moon, 10 km,
500 km from Terra, day 24 h), the Ring (60,000 rocks, 50 km from Terra, 3 km wide, 60 m thick), asteroids Goliath,
Bastion and Pebble (220-420 m, 48-52 km out). The sun was a fixed direction. Rockets (`rocket.cpp`): a build plot with
cockpit, engines, tanks, guidance computer; launch check for thrust-to-weight and delta-v; Kepler coasting in doubles;
orbit at 40 km (raised from 35 km, #3693) is the tier 7 task. Stations (`station.cpp`): a deployed core on an exact Kepler orbit; rockets dock (their
plot joins) and undock. Telescope and suits (oxygen, modules; vacuum is height above the air).

Solar system
- The star is a body at the system origin with mass, radius, light from its position (night sides face away, moons cast
  eclipses) and a heat zone. Terra orbits it: a year of ~24 game days (guess). Seasons (#173) later.
- Planets 30-120 km radius (guess); the Terra-Luna coast stays about 67 game minutes at 1x and Terra's surface gravity
  stays 5.89 m/s^2 (ruled 2026-12-11, #3705; per-vehicle warp shortens the trip); moons at 5-15 planet radii.
- Positions in doubles relative to the parent body; nothing renders in system coordinates.
- Time warp on rails above the air, x5 to x1000 (guess), off near the ground and in combat.
- The Ring and asteroids stay around Terra; an asteroid belt between the inner and outer planets.

Roster (working names) and tiers
| Body | Theme | Unique resource | Hazard (gear) | Tier |
|---|---|---|---|---|
| Luna (Terra's moon) | grey regolith, craters, low g | regolith, helium-3 | vacuum (pressure seal) | 8 |
| Ring and Terra's asteroids | rock field in orbit | ice, nickel-iron | collisions, no gravity | 8 |
| The Belt | hundreds of small bodies | ice, rare metals, cobalt | low g, tumbling rocks | 9 |
| Tempest (gas giant) | banded storms, radiation | deuterium, helium-3 by skimming | radiation, deep well | 10 |
| Ember (Tempest moon) | volcanic, sulfur plains | sulfur, rare earths | lava, eruptions | 10 |
| Ashfall | hot, thin air, ash plains, salt lakes, a night hunter | thorium, lithium salt | heat and thirst (cooling module, water) | 11 |
| Frost (Tempest moon) | ice shell over an ocean | water ice, vents | cold, crushing depth | 12 |
| Glacies | nitrogen glaciers, cryovolcanoes | nitrogen ice, cryo-compounds | extreme cold (heated suit) | 12 |
| Cinder | small, airless, scorched day, frozen night | platinum-group metals, solar at 4x | heat (heat-shielded suit) | 13 |
| Vigil (outer dwarf) | dark, still, an alien relic under the ice | the relic | dark, cold, guardians | 14 |
Magic link (optional): each world may hold a ley node of its kind (fire on Ashfall and Ember, water on Frost, air on
Tempest).

Tiers 8-15, each gated by core research, a milestone and a find; electric tiers climb GregTech-style (EV, IV, LuV, ZPM,
UV):
- 8 Orbit and Luna: stations, the pressure-seal module, Luna landings, regolith and helium-3, ring mining. Milestone: a
  crewed station with a working module.
- 9 The Belt: interplanetary transfers, the manoeuvre planner, asteroid capture and mining; EV. Milestone: a Belt outpost.
- 10 First wave (Tempest, Ashfall, Glacies and the other first-wave worlds, in any order; names are not tiers): gas skimming, the fusion reactor, radiation shielding; IV. Milestone: a running reactor.
- 11 First wave, one world done: heat, thirst and cold gear, thorium and lithium; LuV. Milestone: a self-sufficient base on a first-wave world.
- 12 First wave, a second world done, the late wave opens; ZPM. 13 Late wave (Cinder and others): heat-shielded landers; UV. Voltage stays on Terra, so planet order never changes it.
- 14 Late wave, a second world done. 15 Vigil: the relic, its guardians, the precursor gate. The first interstellar jump is an untiered epilogue opened by resolving the Vigil.
- Ruling 2026-12-11 (#3664 (design phases III-IV), #3665 (tier renumbering and voltages); decisions.md "Phases III-IV:
  milestones, numbering and voltages"): one voltage per tier, EV T9, IV T10, LuV T11, ZPM T12, UV T13 (was LuV T12,
  ZPM T13, nothing at T11); the fusion reactor moves from EV to IV (T10). tiers.txt T8-T13 are rewritten to these
  destinations. Gates are now 4 milestones from any track (not "core research, a milestone and a find"); the
  milestones above become tech-track milestones. T13 stays about Cinder (no Vigil preparation there).
- Ruling 2026-12-11 (#3664, #3804 (explore route natural gates and relics)): **each route has its own off-world
  travel** (mirror rule); rockets are tech's. Magic: waystones and gates (pending a magic design session). Civ: the
  civ's own tech or magic grows far enough to build rockets or gates; from T9 each civ tier needs an off-world colony.
  Explore+combat: natural gates found in the world and repaired with relics (endgame.md, "Gates and relics").
- **Ruling later 2026-12-11 (decisions.md "Other planets: waves and tier line-up", "The Vigil, phase V"): the roster
  table and the tier list above are superseded** from T10 on. See "Planet waves (2026-12-11)" below.

Planet waves (user, 2026-12-11, #1262)
- **Line-up:** T8 the space tutorial (the ring and Luna); T9 the Belt; T10-T12 the first wave; T13-T14 the late wave;
  T15 the Vigil; then the fold drive and the first jump as an untiered epilogue opened by resolving the Vigil. T10-T14
  no longer name a body: they open by planets done.
- **Choice:** after the space tutorial the player picks which planet to visit first (like Factorio's inner planets).
  Two bodies are required per wave; the rest are optional, for varied playthroughs, and doing all gives the biggest
  advantage (exports and milestones).
- **First wave (six bodies, all open at T10):** Tempest, Ashfall, Glacies, a crystal world (#3820 (crystal world)), a
  heavy world (#3821 (heavy world)), a precursor ruins world (#3822 (precursor ruins world)). One done opens T11, a
  second opens T12 and the late wave.
- **Late wave (four bodies, T13-T14):** Cinder, an ocean world (#3823 (ocean world)), a void world (#3824 (void
  world)), a bug jungle (#3825 (bug jungle)). One done opens T14, a second opens T15.
- **Voltage stays on Terra:** EV..UV come from Terra research, one per tier, so any planet order works. Planets add
  signature machines, resources and tools.
- **Per body:** rule breaks; a local-only signature machine and intermediate; one export that changes life on Terra;
  a full ecology whose life uses the world's hazard, plus a lair boss (#3365 (boss lairs on every body)). Hazards
  degrade (slow down, warn first) on Luna, the Belt and the first wave; late-wave bodies may hard-stop, Aquilo-style.
- **Design principles** (research note `Z:\claude-media\notes\design\2026-12-11-planets-research.md`, section 4): break
  one core rule, not the art; a signature machine and a local-only product; the hazard is also the resource; bring home
  something that changes the home game; don't make every planet repeat the boot-up; teach the wall before it hits and
  avoid all-or-nothing chains; cross-planet fixes (one body's product eases another's hazard); the body type picks the
  extraction verb.

| Body | Wave (tier) | Rule breaks | Signatures | Export |
|---|---|---|---|---|
| Luna | tutorial (T8) | no air: sealed habitats, burning needs piped oxygen | low-g shipyard, regolith sinter (lunar glass, ceramics), far-side observatory | cheap launches |
| The Belt | own tier (T9) | no ground: catch, tether and anchor drifting rocks | rock tugs and crusher rig (nickel-iron, platinum, iridium), zero-g foundry (perfect crystals, foam metals) | elevator or mass-driver parts, precious metals, rock drops to Terra |
| Tempest | first | prevailing wind pushes items, fluids, shots, player; forecastable lightning | lightning capacitor bank (storm cells, fusion fuel), atmospheric scoop, storm-glass kiln | storm cells, fusion fuel |
| Ashfall | first | lava is the ore; ash falls as voxel layers and buries machines | lava foundry, ash fertiliser works, caldera forge | lava-cast parts, fertile ash soil |
| Glacies | first | machines need heat (slow, never dead-lock); ice shelves crack and melt | cryo works (superconductors, cryo-fluids), ice-core drill | cold stores (#3802 (light food spoilage)), cryo superconductors |
| Crystal world (#3820) | first | power through sound: no wires, tuned vibration between crystal pylons (matching frequencies is the puzzle); resonance: running machines vibrate nearby crystal, too much in one place shatters crystal ground and parts (layout and damping over throughput) | resonance lathe (flawless tuned crystals: lenses, oscillators, focus gems), crystal garden (living crystal for order and crystal essence) | tuned crystals boosting Terra's lasers, electronics and spell foci; a crystal seed that grows small resonance fields on Terra |
| Heavy world (#3821) | first | load limits: every structure and stack has one, tall builds and heavy machines need supports or collapse, short jumps, painful falls; crushing pressure: dense air, fluids behave differently, hollow parts crush unless reinforced | compression press (neutronium-dense alloys, pressure-formed gems), gravity well generator (power from falling mass) | ultra-dense alloy (smaller, stronger Terra machines); gravity anchors and lifts for Terra |
| Ruins world (#3822) | first | live defences: the precursors' systems still run, building or mining near active ruins draws sentries, disable sectors to settle, Helldivers-style objectives inside; salvage only: no ore, every material salvaged from ruins and recycled with random outputs (Fulgora-like) | precursor fabricator (restored machines: gate components, relic frames), the archive (decoding the precursors' records) | precursor tech that upgrades Terra machines one quality tier; research leaps and the lore that points to the Vigil |
| Cinder | late | day side overheats machines; solar flares on a warning timer | star-forge (late alloys and crystals for the Vigil answers), solar collector array | star-forged alloys (the late alloys and crystals the Vigil answers and top-tier Terra machines need); beamed solar power from the collector array to Terra |
| Ocean world (#3823) | late | no land (submarines, pressure domes, trenches); tides and currents drift floating bases | pressure forge, abyssal harvest, tidal generators | pressure-forged alloys for Terra's late machines; abyssal organisms for alchemy and bio-tech |
| Void world (#3824) | late | no sunlight (light is a resource you make and carry; void magic peaks; creatures hunt by light); warping zones | void condenser, void lens | dark matter and void essence (late alloys, void magic, light-free power) |
| Bug jungle (#3825) | late | expanding hives attack by pollution and noise; drop-in missions with extraction | bio-tech from bug parts | bio-tech (chitin armour, acid processing, bio-ammo); tamed bug workers |

Design passes for the six new bodies: user rulings 2026-12-11 on each issue (decisions.md, "Planet design passes: the
six new bodies"). Every body's life uses its hazard. Exceptions to the first wave's "degrade, never dead-lock" rule
(user, later 2026-12-11): the crystal world's shattering and the heavy world's collapses may hard-fail like the late
wave.

**Ember and Frost** (the old roster's two Tempest moons) are in neither wave: they become **postgame bodies for the
star-sandbox epilogue** (user, 2026-12-11, #1262, #1280, #1282). Their roster rows above keep their old themes as a
starting point. **The Vigil (T15)** is a Halo-like ring world housing a precursor AI and the
imprisoned devourer; the relic is on it. The only way in is one precursor gate repaired with relics from both waves;
every route uses it (endgame.md, "The Vigil, phase V").

Stations (tier 8)
- Free-floating: any parts in orbit form a station; docking grows it; a docked rocket's plot joins the station body.
- Modules are sets of parts: habitat, airlock, storage, power (solar, batteries, later a reactor), docking port, factory
  module (same machines as the ground), greenhouse.
- Pressure: sealed modules hold air; a breach vents the module it is in; doors isolate it; a suit's seal module lets you
  work outside. As built: rooms are found by flood fill over the plot's cells; full parts and shut doors (Hatch, Airlock)
  wall them off, open doors join them. Pressure is not saved and starts at 1 atm on load when the station has a reserve, else empty. A removed or destroyed wall
  vents its room at once; once sealed again the room is empty and refills while the plot has a working StationCore and the
  station's air reserve lasts.
  The airlock is two doors with an interlock, no pump.
- Air: a canister-fed reserve comes first. As built: one reserve per station (saved; a new station starts empty, older
  saves load full), filled with oxygen canisters (I on the core plot) through a neutral "add air" input; refilling a
  vented room or lock chamber costs reserve. Sizes are GUESS (ship_parts.txt). Not built: a hole that keeps leaking.
- Damage: a destroyed part stays attached and stops working until repaired. As built: walls, doors, ports, module parts
  and the core stop working when destroyed, and the repair kit mends them; machines and power ignore damage, clients are
  not sent it, and nothing damages a station yet. Sources (decided, not built): micrometeorites (rare), collisions.
- Docking: manual with aids (closest approach, relative speed, alignment); an autopilot docking module at HV.
- Zero-g recipes only on a station; supply by rocket, later logistics and a scheduled cargo shuttle; a station thruster
  module raises or moves the orbit; no orbital decay (guess).

Travel and physics (on Plan 11's frames: each body has an SOI, patched conics)
- Manoeuvre planner at tier 9; before it, fly by eye with the orbit line.
- Engines by tier: chemical (7), nuclear thermal (10), fusion (11+), a late ion drive for cargo (guess).
- Landing: entry heat on bodies with air, parachutes, powered landings on airless moons, landing legs.
- Unflown craft stay on rails; far bases on the summary sim; only the nearby body at full detail.

Interstellar (tier 15)
- The home system is hand-designed; other stars are generated from the seed and the star's position: a star type (red
  dwarf, yellow, blue giant, binary), 3-6 bodies from theme pools, one hook each (ruins, a derelict, a second relic).
- The relic teaches a fold drive: a huge part needing fusion at full output and a rare material from each world. The
  jump: a charge-up, a few minutes' transit, arrival at the new star's edge; distances between stars not simulated.
- A dozen reachable stars at first (guess). The first jump ends the main ladder; after it the stars are a sandbox.
  Multiplayer: several systems per server, only occupied ones simulated.
- Ruling 2026-12-11 (decisions.md, "Win condition: the Vigil crisis"): the Vigil gates the first jump. Resolving the
  Vigil crisis, by any of its four answers (fold, seal, destroy, negotiate), is what opens the first interstellar jump;
  the stars stay a sandbox after it. "The relic teaches a fold drive" is the tech answer's path, not the only one.
- Ruling later 2026-12-11 (decisions.md "The Vigil, phase V", "Phase V milestones, T15"): interstellar is no longer
  tier 15. The fold drive and the first jump are an untiered epilogue after the Vigil (T15). The tech answer's fold
  field is the fold drive's first use and brings the drive first; the other answers reach it later in their postgames.

Technical constraints
- Each landable body needs its own field at Terra's quality; the erosion bake (~80 s for Terra, measured) runs in the
  background on approach, cached with the save. Per-body region saves; an unvisited body costs nothing.
- The spawn preload ring costs ~2 GB VRAM on Terra; only the current body keeps one, others hold coarse LODs.
- Far bodies are lit spheres with a baked texture; the physical sky (#142) generalises to per-body atmospheres.
- A body with no players and no running factory is frozen; the dedicated server keeps up to 32 players across bodies.
- A world file per body (radius, gravity, air, biomes, resources, creatures, sky).

What Plan 13 superseded in Plan 3 (2026-11-11)
- Plan 3 put the moon and ring at tier 8 and kept tiers 9-10 on Terra (M24: anorthite, helium-3, nickel-iron, platinum,
  iridium; superconductors, a fusion reactor, a mass driver built at home), with the second planet from tier 11. Plan 13
  replaces that numbering with one destination per tier from 8 (Belt 9, Tempest and fusion 10). The ladder rework
  (decisions.md) records "tiers 8+ follow Plan 13 (8 Orbit+Luna, 9 Belt, 10 Tempest+fusion)".
- Plan 3's open questions were answered by #1004 (2026-11-19) and carried into Plan 13: one hot second planet,
  Ashfall, at tier 11; stations first; free-floating stations; a pressure-seal module any suit can fit (replacing
  Plan 3's "explorer suit only" vacuum rule); destroyed parts stop working, not fall off; manual docking with aids.
- Still valid from Plan 3 as history: rocket part health and repair, the four-seat cabin with life support, the quest
  events (orbit, dock, reentry, repair, spacewalk, land:<body>), the space regression set. Not carried forward
  explicitly: Plan 3's gates (`--test-orbit` 60 km orbit, `--test-planet2`, `--test-station`).

## Decisions
- 2026-11-19 (#1004): second planet Ashfall (thin air, ash plains, salt lakes, a night hunter; thirst matters), the tier
  11 destination, designed after body frames; stations first, then Ashfall; free-floating stations; a pressure-seal
  suit module any suit can fit; destroyed parts stay attached but stop working until repaired; docking manual with aids,
  an autopilot docking module later at HV; lightning strikes tall metal (lightning rods), floods only through the water
  sim.
- 2026-11-21 (Plan 13 decisions): roster as proposed (six planets, about ten moons; working names); the star is a body,
  Terra orbits it, light from its position, eclipses, a year of ~24 game days, seasons later; short transfers (20-60
  game minutes); in multiplayer the server warps only when every player is on rails or asleep; one destination per tier
  (8-15); Vigil's relic teaches a fold drive; generated star systems as the open-ended late game; the first jump ends
  the main ladder. *(Amended 2026-12-11: resolving the Vigil crisis opens the first jump; see above. Roster and
  one-destination-per-tier superseded the same day by the planet waves.)*
- 2026-12-11 (#1262, #3664, #3662): planet waves (above); voltages stay on Terra; the Vigil is a ring world at T15
  reached by one precursor gate; the jump is an untiered epilogue. See decisions.md.
- Later 2026-12-11 (#1262, #1280, #1282, #3820-#3825): Ember and Frost become postgame bodies for the star-sandbox
  epilogue; design passes for the six new bodies (table above); planet waves are pools, each planet about 30 h (#3664).
- 2026-12-11 (#3705): Terra gravity stays 5.89 m/s^2 (resources/data/worlds/terra.txt, gravity auto: 9.81 * 60 km / 100 km)
  and the Terra-Luna coast stays about 67 game minutes at 1x; per-vehicle warp (decisions.md, "Multiplayer rules")
  shortens the trip. The "short transfers (20-60 game minutes)" of 2026-11-21 above was the research guess, not this ruling.
- 2026-11-22 (decisions.md): stations become Fixed(station) frames in Plan 11 F5 (with a free-fall term); the asteroid
  ship's flight moves to frames in F8.
- Taken as recommended unless Dewey says otherwise (Plan 13, "still open"): optional side worlds inside a tier (yes); one
  or two hostile species per landable world; electric tiers past HV GregTech-style, one per tier from 9.

## Build status and steps
Steps run after Plan 11 F3-F5, each a PR with a test and an A/B switch. States from gh api, 2026-12-08.
| Step | Issue | State |
|---|---|---|
| 1 The star as a body | #1273 | Building: star helpers (#1341), star body kind and sun direction behind RAYLIBGAME_STAR=1 with eclipses (#2642) merged; left: the sun disc's angular size from radius and distance, Terra's real orbit (waits on Plan 11 frames #667); features.md: "In review" |
| 2 Data-driven bodies | #1274 | closed (done); Luna's world file exists |
| 3 Stations v2 | #1275 | Building: air model and docking aid (#2657), rooms (#2668), breathable sealed rooms (#2677), Hatch part (#2790), airlock, repair kit, seal module, module parts (#5115) merged; open: damage source, air reserve and leak, broken machines, docking aids |
| 4 Luna as a destination | #1276 | Building: autopilot lands on Luna (#2661); tier 8 has "visit ring" and "visit moon" tasks; open: lander parts, low-g mining feel, tier 8 milestone (needs a Luna sample find and a station build hook in code) |
| 5 Per-body bake and region saves | #1278 | open (waits on Plan 11 F7) |
| 6 The Belt and manoeuvre planner | #1279 | open |
| 7 Tempest, skimming, fusion; Ember (postgame since 2026-12-11) | #1280 | open |
| 8 Ashfall (own design pass first) | #1281 | open |
| 9 Frost (postgame since 2026-12-11), Glacies, Cinder | #1282 | open |
| 10 Vigil and the relic | #1283 | open |
| 11 Fold drive and generated systems | #1284 | open |
features.md: steps 7-11 wait on frames.

## Open questions
- Hatch cost and gate: the user (2026-12-08) gave this to Progression for proper design balancing; no values ruled.
- Star size and distance are GUESS values (features.md); the angular size of the sun disc depends on them (#1273).
- #1275 comment (2026-11-30), asked before building: one Airlock and one Hatch part (no seal module yet); leak over time
  later (instant vent as the default); repair a destroyed wall with the existing build/repair tool. The session said it
  would proceed in that order unless told otherwise; no answer recorded.
- #1276 comment (2026-11-30): should tier 8 get a milestone, or Luna content stay as tasks? (Progression's #2700 later
  allowed tier 8 milestones, but validation needs a find and a build line.)
- Plan 13's pending recommendations (side worlds, hostile life, electric tiers) were assumed, not answered.

## Not reached
- Plan 3's embedded milestone-order diagram (a node inside the page) was not read; the surrounding text says space
  tests first, stations before the second planet.

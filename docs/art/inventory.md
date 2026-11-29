# Art inventory (#2451)

Every code-built model the game draws, from the `art/inventory` scenario (tests/scenarios/art_inventory.cpp, 2026-11-29,
staging 75d0411f + this branch). Each model is placed alone on the sandbox by day and shot from four sides (front-right,
back-right, back-left, front-left, 30 degrees up) into one contact sheet.

- Sheets: `Z:\claude-media\art-inventory\2026-11-29\sheets\<kind>_<id>.png` (share `claude-media/art-inventory/2026-11-29`);
  overview mosaics `overview_1..4.png` there. Baselines for before/after: `claude-media/raylib-baselines/art_inventory/`.
- Rerun: `game.exe --scenario art/inventory --scenario-out <dir>` (about 90 s; tag `art`, not in the runner's tiers).
  After a model swap its sheet's check reports the % difference against the baseline (never fails);
  `RAYLIBGAME_BASELINE_UPDATE=1` takes the new look as the baseline.
- Raw numbers: [inventory.tsv](inventory.tsv). Triangles = instanced boxes x 12 + instanced cylinders x 48 + the plot's part
  mesh (machine casings and building shapes). No model has a texture map; part casings get the parts shader's procedural
  brick/panel pattern (plots.cpp), everything instanced is flat colour.
- Not covered here, each has its own scenario: trees (visual/tree-species), small flora (visual/small-flora), belts
  (visual/belts), held items (visual/held-items). Not covered at all yet: crops (farming.cpp `Farm_Draw3D`), the ship
  (ship.cpp:225, raylib `DrawCube` + wires, unlit), fishing bobber, flares, formed multiblock structures
  (multiblockmodels.cpp), the player's own first-person hands (viewmodel.cpp).

## Roughness ranks (GUESS, for the user to confirm)

1. **Creatures and the avatar**: the rough part the user named (animation). One procedural box rig per body plan
   (quadruped / biped / hexapod, animals.cpp:2514) proportioned from animals.txt; the humanoids reuse the avatar rig
   (avatar.cpp:84). Gaits are sine swings of rigid boxes: no squash, no IK, no foot planting, no clips.
2. **No model at all**: the part draws as its plot cell box (12-48 triangles): the anvil, bellows, bloomery, the steam/LV
   assemblers, compressor, cutter, gearbox, stress gauge, research table, essence tank, every rocket and station part,
   the multiblock casing/hatch, pipes, outlets, conveyors, cables, plates, levers, the ruin cache, the bed.
3. **Visible defects**: the water wheel's paddles float off its rim; the windmill's sails reach far past its one cell
   (a blade dips into the ground when it stands on the ground).
4. **Machines with a casing and a few details** (1-30 boxes/cylinders on a textured cell box): readable, flat colour.
5. **Building shapes and simple props** (cube, slope, slab, fence, gate, ladder, torch, banners): fine as they are.

Attached issues: #1962 (machine detail models (instanced) render near-black in daylight), #2172 (creatures drawn out of
view), #2173 (avatars drawn out of view), #1719 (static .glb pipeline), #1996 (Blender refinement pass).

## Style-test slice candidates (#2452)

Recommendation (GUESS): **woolback** (the quadruped rig most animal species share; rank 1), **the avatar** (also drives the lost
miner and cave scavenger; rank 1), **the furnace** (the most-built early machine: casing, door, fire glow; tests a
textured casing) or **the anvil** (no model today; small and iconic), and **the pickaxe** (hand tool, composed
materials, #1449).

## Table

| Rank | Kind | Id | Name | Triangles | Boxes | Cylinders | Animated | Built in | Notes |
|---|---|---|---|---|---|---|---|---|---|
| 1 | animal | thornback | Thornback | 324 | 27 | 0 | procedural gait | `src/space/animals.cpp:2514 (DrawAnimalModel)` |  |
| 1 | animal | tunnel_lurker | Tunnel lurker | 312 | 26 | 0 | procedural gait | `src/space/animals.cpp:2514 (DrawAnimalModel)` |  |
| 1 | animal | lost_miner | Lost miner | 300 | 25 | 0 | procedural gait | `src/space/avatar.cpp:84 (DrawBody)` | avatar rig (avatar.cpp:84) |
| 1 | animal | woolback | Woolback | 300 | 25 | 0 | procedural gait | `src/space/animals.cpp:2514 (DrawAnimalModel)` |  |
| 1 | animal | hornhide | Hornhide | 288 | 24 | 0 | procedural gait | `src/space/animals.cpp:2514 (DrawAnimalModel)` | near-black body (data colour 40,40,40) reads as a silhouette |
| 1 | animal | cave_scavenger | Cave scavenger | 264 | 22 | 0 | procedural gait | `src/space/avatar.cpp:84 (DrawBody)` | avatar rig (avatar.cpp:84) |
| 1 | animal | dusk_stalker | Dusk stalker | 264 | 22 | 0 | procedural gait | `src/space/animals.cpp:2514 (DrawAnimalModel)` | near-black body |
| 1 | animal | plains_runner | Plains runner | 264 | 22 | 0 | procedural gait | `src/space/animals.cpp:2514 (DrawAnimalModel)` |  |
| 1 | animal | clucker | Clucker | 180 | 15 | 0 | procedural gait | `src/space/animals.cpp:2514 (DrawAnimalModel)` |  |
| 1 | animal | creature_nest | Nest | 60 | 5 | 0 | minimal | `src/space/animals.cpp:2514 (DrawAnimalModel)` | static |
| 1 | animal | mineral_ooze | Mineral ooze | 60 | 5 | 0 | minimal | `src/space/animals.cpp:2514 (DrawAnimalModel)` | wobble only |
| 1 | animal | ruin_sentinel | Ruin sentinel | 60 | 5 | 0 | minimal | `src/space/animals.cpp:2514 (DrawAnimalModel)` | static; eye glows on charge |
| 2 | part | EssenceTank | essence tank | 72 | 2 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 2 | part | Bed | bed | 56 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Bloomery | bloomery | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Cabin | cabin | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` | rocket parts: bare boxes |
| 2 | part | Cockpit | cockpit | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Compressor | compressor | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Cutter | cutter | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | FuelTank | fuel tank | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | LvAssembler | LV assembler | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Meteorite | meteorite | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | ResearchTable | research table | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | RocketEngine | rocket engine | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` | rocket parts: bare boxes |
| 2 | part | StationCore | station_core | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | SteamAssembler | steam assembler | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | MbController | multiblock controller | 24 | 1 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 2 | part | Anvil | anvil | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` | no anvil shape at all (only the workpiece bar, #1613) |
| 2 | part | Bellows | bellows | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Cable | cable | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Conveyor | conveyor | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | GasVent | gas vent | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Gearbox | gearbox | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Guidance | guidance computer | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | LandingLeg | landing leg | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Lever | lever | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | MbCasing | machine casing | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | MbHatch | machine hatch | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Outlet | water outlet | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | Pipe | water pipe | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | PressurePlate | pressure plate | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | RuinCache | sealed cache | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 2 | part | StressGauge | stress gauge | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 3 | part | WaterWheel | water wheel | 624 | 48 | 1 | spins | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` | paddles float loose off the rim |
| 3 | part | Windmill | windmill | 192 | 8 | 2 | spins | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` | sails far outside its 1-cell footprint; a blade dips into the ground at ground level |
| 4 | part | Campfire | campfire | 468 | 15 | 5 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | FusionReactor | fusion reactor | 432 | 32 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Saw | mechanical saw | 360 | 18 | 2 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | BoreholeRig | borehole rig | 348 | 13 | 3 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | Refinery | refinery | 336 | 0 | 6 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | LargeCogwheel | large cogwheel | 324 | 19 | 2 | spins | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | HvLab | HV lab | 312 | 2 | 5 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | LvLab | LV lab | 312 | 2 | 5 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | MvLab | MV lab | 312 | 2 | 5 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | SteamLab | steam lab | 312 | 2 | 5 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | CokeOven | coke oven | 264 | 2 | 4 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | RotarySieve | rotary sieve | 264 | 6 | 3 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | SteamMacerator | steam macerator | 264 | 2 | 4 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Boiler | steam boiler | 240 | 0 | 4 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | RotaryPump | rotary pump | 240 | 4 | 3 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | ArcFurnace | arc furnace | 216 | 2 | 3 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | BlastFurnace | blast furnace | 216 | 2 | 3 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Distillery | distillery | 216 | 2 | 3 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Cogwheel | cogwheel | 204 | 9 | 2 | spins | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | ChemicalReactor | chemical reactor | 192 | 0 | 3 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | LvBoreholeRig | LV borehole rig | 192 | 8 | 1 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Generator | generator | 168 | 2 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | HandPump | hand pump | 168 | 2 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | HvGenerator | HV generator | 168 | 2 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Kiln | kiln | 168 | 2 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Macerator | macerator | 168 | 2 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | MvGenerator | MV generator | 168 | 2 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Battery | battery | 156 | 1 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Lathe | lathe | 156 | 1 | 2 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | Millstone | millstone | 156 | 1 | 2 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | Miner | miner | 156 | 5 | 1 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Press | mechanical press | 156 | 1 | 2 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | SteamEngine | steam engine | 156 | 1 | 2 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | Wiremill | wiremill | 156 | 1 | 2 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | AlloySmelter | alloy smelter | 144 | 0 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Electrolyzer | electrolyzer | 144 | 0 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | WaterPump | water pump | 144 | 0 | 2 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | MassDriver | mass driver | 120 | 6 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Mixer | mixer | 120 | 2 | 1 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | TripHammer | trip hammer | 120 | 2 | 1 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | Cauldron | cauldron | 108 | 1 | 1 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Centrifuge | centrifuge | 108 | 1 | 1 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Dynamo | dynamo | 108 | 1 | 1 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | ForgeHammer | forge hammer | 108 | 5 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Furnace | furnace | 108 | 5 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | HandCrank | hand crank | 108 | 1 | 2 | spins | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | ManaDynamo | mana dynamo | 108 | 5 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | ManaSiphon | mana siphon | 108 | 1 | 1 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Motor | electric motor | 108 | 1 | 1 | no | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 4 | part | OreWasher | ore washer | 108 | 1 | 1 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | PrecisionAssembler | precision assembler | 96 | 4 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Chest | chest | 72 | 2 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 4 | part | Shaft | shaft | 60 | 1 | 1 | spins | `src/space/rotationmodels.cpp (+ machinemodels.cpp:136 casing)` |  |
| 5 | part | ClaimBanner | claim banner | 72 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | ClaimBanner2 | bronze claim banner | 72 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | ClaimBanner3 | steel claim banner | 72 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | ClaimBanner4 | titanium claim banner | 72 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Snare | snare | 60 | 4 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 5 | part | Block | block | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Fence | fence | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Gate | gate | 48 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Torch | torch | 36 | 2 | 0 | no | `src/space/machinemodels.cpp:136 (DrawMachine) + plot cell box` |  |
| 5 | part | Farmland | farmland | 32 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Cube | cube | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Ladder | ladder | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Pane | pane | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Panel | panel | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Post | post | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Slab | slab | 12 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Slope | slope | 8 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |
| 5 | part | Corner | corner | 6 | 0 | 0 | no | `src/engine/plots.cpp:898 (cell box only)` |  |

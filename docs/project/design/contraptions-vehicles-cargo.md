# Contraptions, vehicles and cargo

State: Designed (2026-12-22). Tracking: #159 (Create-style contraptions and vehicles), #3839 (assembly core), #3841
(free-form vehicles), #5634 (inventory and cargo), #5635 (physics trial), #5636 (shaft speed limits).
Sources: the user's answers of 2026-12-22 (docs/notes/decisions.md); research notes in claude-media/notes/factory/
2026-12-22-create-internals.md, -create-addons-vehicles.md, -our-contraption-state.md. Page for the user:
https://claude.ai/artifact/XM9riGiZRUB8TEv3PYRLug. Numbers marked GUESS are starting values.

## Two systems
1. **Machines by rule (as in Create).** A bearing, piston or gantry moves its load by a fixed function of its shaft's
   speed. No mass, no forces. Host-owned, exact, easy to save and send.
2. **Vehicles by physics (as in Create Aeronautics).** One rigid body per vehicle, mass and inertia from its parts. Its
   bearings and pistons still move by rule on board, and their mass counts. Only a special swivel joint makes a second
   body. Rotation becomes force at a few parts: wheels, propellers, joints; one simple formula each.

We learn from behaviour and copy no code or assets (Sable is PolyForm Shield; Create's assets are All Rights Reserved).

## Machines
- Bearing: RPM x 6 degrees a second, sign = direction, 4 SU per RPM whatever the load. At speed 0 it settles on the nearest
  quarter turn and places its parts. Follow-ups: place only near the start, never place, exact-turn gearshift.
- Piston, gantry: speed from RPM, same stops. Collision follows the whole path of a step, never only its end.
- Differences from Create, with reasons: an overloaded network slows instead of stopping (user, 2026-12-22); placing never
  destroys world blocks, the load stays lifted until there is room; a turning load stops at terrain.
- Next: glue or chassis to choose what moves, motion in multiplayer (speed changes plus slow correction), working tools on
  board (enter a new cell, may hold the body back), riding.
- Shaft speed limits by material (#5636): the weakest part limits the whole network, as overload does. Bearings, pistons
  and gantries keep a low limit; machines keep their own top speed. Very high speeds are for turbines, centrifuges, turbo
  pumps, flywheels and the like.

## Vehicles
- Physics library trial first (#5635), Jolt as the first candidate; the user is open to a library if it is robust and fits.
- Local simulation frame per vehicle, gravity toward the planet. Ray-cast wheels. Springs and motors scaled to the mass
  they carry. The driver's client predicts, the host decides.
- Centre of mass, lift and thrust are shown while building. Stability comes as parts (gyro, height hold).
- One saved record per assembly. Every vehicle is its own shared object (#336).
- Purpose: tools on board (tractor, digger, crane), faster transport, mobile base, bulk cargo.

## Inventory and cargo (#5634)
| Need | Answer |
|---|---|
| Slots | suit mods and upgrades; fewer slots at the start (GUESS 30 + 10 hotbar, set after measuring) |
| A few each of many types | pouches and backpacks: many small cells (GUESS 40 x 100), less weight inside, upgrades (#5638) |
| Junk | a free pickup filter per material: collect, keep up to N, leave (#5637) |
| Carrying more | strength skills, exosuit |
| Bulk | carts, trucks, trains |

- Everything has weight, tools only a little; no free allowance per material (user). Stack sizes stay.
- Weight never refuses a pickup: above a comfortable load (GUESS 2,000 raw items) the player slows, then stops sprinting.
  GUESS: handcart 5,000, truck 20,000, train wagon 60,000. The best load on foot stays clearly under the first truck.
- Tools on a vehicle fill its hold. Building and crafting use nearby chests and vehicle holds.
- Rifts and other fast travel take only a comfortable load. A few large pieces need a crane or truck.
- Pouches and the filter come first; weight and fewer slots arrive with the first cart. A world setting turns weight off.

## Build order
1. Finish the machines: RPM, stops, glue, multiplayer, then tools on board.
2. Riding on anything that moves.
3. Physics trial (can run beside 1 and 2).
4. First cart and truck, with cargo and weight.
5. Trains: they follow a track graph, need no vehicle physics, and keep running while far away.
6. Hovercraft, boat, balloon, aircraft.

Order of what is next for steps 1 and 2 (Planner, 2026-12-24): the saw arm, then riding, then glue, all before the T3 travelling harvester.

## Open
- The result of the physics trial. Weights per material. How a vehicle crosses plot frames when it lands on a grid.
- How far a moving body may be from players and still simulate fully.

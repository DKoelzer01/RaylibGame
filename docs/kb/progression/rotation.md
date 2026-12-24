---
id: progression.rotation
title: Rotation networks (shafts, cogs, sources, stress)
kind: subsystem
area: progression
topics: [factory, rotation, machines]
sources: [src/engine/rotation.h, src/engine/rotationplot.h, src/engine/rotationsources.h, src/engine/factory.cpp:RotationStep, tests/scenarios/factory_rotation.cpp, "#1269", "#1734", "#2422"]
paths: [src/engine/rotation.cpp, src/engine/rotation.h, src/engine/rotationparts.cpp, src/engine/rotationplot.cpp, src/engine/rotationsources.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ce0e85ca kb-batch-11
status: reviewed
---
Mechanical power in the style of Create, solved per plot each tick (`RotationStep`, before power nets).

**Rules** (`src/engine/rotation.h`):
- Speeds are integers in milli-RPM. The fastest source sets a network's speed; cogs change ratio and direction.
- Each source gives stress capacity, each machine asks for stress. When demand exceeds capacity the whole network slows:
  `ratio = min(1000, capacity * 1000 / demand)` permille. A machine below its minimum speed is `TooSlow` and makes no progress.
- A network jams on a gear loop, a ratio span above `kMaxRatioSpan` (4096) or opposed directions.
- Part speed limit (#5636, #5966): shafts, cogwheels and gearboxes have one, wood `kWoodLimitRpm` 128, iron
  `kIronLimitRpm` 256 and steel `kSteelLimitRpm` 1024 (`Part::material` 1 iron, 2 steel).
  The stress gauge has no metal variant and takes the 1024 limit. Over a limit,
  the whole network slows until its most exceeded part is at its limit, so gear ratios hold; no node is clamped alone.
  The lower of this and the stress ratio applies, and stress counts the full nominal speed.
- `kMaxRpm` 1024 limits sources only (the steam turbine; every other source turns at 64 RPM at most). A machine's progress is at most `kMaxProgressPermille` (4000) of its base rate.
- Status: Stopped, Running, Slowed, TooSlow, Idle, Jammed.

**Example** (the `factory/rotation` scenario's header): a hand crank gives 256 SU at 32 RPM; a millstone asks 128 SU at
32 RPM and needs 16 RPM. Two millstones: full speed. Four: 50% (16 RPM, slowed, working). Five: 40%, they stall.

**Parts.** `rotationplot.*` maps plot parts and their orientation to solver nodes on the main thread when the layout
changes; the factory keeps one `RotationPlot` per plot. Sources that depend on the world (water wheel, windmill) are
sampled on the main thread twice a second (`rotationsources.*`) and handed over as integers with
`Factory::SetSourceRpm`. A dynamo or alternator makes its `machines.txt` EU a tick (32 LV, 128 MV) at its rated speed (64, 1024 RPM); a motor takes `kMotorEuPerTick` 16; a steam
engine takes `kEngineSteamPerTick` 8.

**Turbine and alternator (#5966).** The turbine (power `turbine`, 2048 SU at 1024 RPM) takes its `machines.txt` steam (8) through
pipes, or from a boiler or steam hatch against it, and turns at the share it gets. The alternator (2 SU/RPM) stalls under 512 RPM,
so an iron or wooden part between them stops it. Both numbers sets are guesses. Far, a turbine draws from the first ordinary
boiler of its steam net. Cogs are drawn at most 9 degrees a frame (`RotationModels_DrawnTurn`), so fast teeth do not alias.

**Ports are derived, not saved.** `RotationPlot_Describe` computes a machine's shaft ports from its footprint cells each
time the layout is described: every outer face along its axis, plus every outer face across it for the millstone, steam
lab and steam assembler (#3016). Changing which faces a machine ports on needs no save or protocol change.

**Machines on shafts** (`machines.txt` power `rotation`): millstone, mechanical_saw, mechanical_press, lathe, wiremill,
trip_hammer, mixer, rotary_sieve, rotary_pump, borehole_rig, steam_lab, bellows, steam_assembler.

**Why integers.** The same shaft speeds on host, client and any worker order.

**Do not** put floats in `rotation.*`, `rotationparts.*` or `rotationplot.*`; world floats are converted in
`rotationsources.cpp` only.

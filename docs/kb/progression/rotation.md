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
verified: 2026-12-22 42c3d624 kb-review-set-B
status: reviewed
---
Mechanical power in the style of Create, solved per plot each tick (`RotationStep`, before power nets).

**Rules** (`src/engine/rotation.h`):
- Speeds are integers in milli-RPM. The fastest source sets a network's speed; cogs change ratio and direction.
- Each source gives stress capacity, each machine asks for stress. When demand exceeds capacity the whole network slows:
  `ratio = min(1000, capacity * 1000 / demand)` permille. A machine below its minimum speed is `TooSlow` and makes no progress.
- A network jams on a gear loop, a ratio span above `kMaxRatioSpan` (4096) or opposed directions.
- Limits: `kMaxRpm` 256; a machine's progress is at most `kMaxProgressPermille` (4000) of its base rate.
- Status: Stopped, Running, Slowed, TooSlow, Idle, Jammed.

**Example** (the `factory/rotation` scenario's header): a hand crank gives 256 SU at 32 RPM; a millstone asks 128 SU at
32 RPM and needs 16 RPM. Two millstones: full speed. Four: 50% (16 RPM, slowed, working). Five: 40%, they stall.

**Parts.** `rotationplot.*` maps plot parts and their orientation to solver nodes on the main thread when the layout
changes; the factory keeps one `RotationPlot` per plot. Sources that depend on the world (water wheel, windmill) are
sampled on the main thread twice a second (`rotationsources.*`) and handed over as integers with
`Factory::SetSourceRpm`. A dynamo makes `kDynamoEuPerTick` 32 EU per tick; a motor takes `kMotorEuPerTick` 16; a steam
engine takes `kEngineSteamPerTick` 8.

A machine's shaft ports are not saved or sent: `RotationPlot_Describe` derives them from its footprint (every outer face
along its axis; millstone, steam lab and steam assembler also every outer face across it, #3016). Changing which faces
port needs no save or protocol change.

**Machines on shafts** (`machines.txt` power `rotation`): millstone, mechanical_saw, mechanical_press, lathe, wiremill,
trip_hammer, mixer, rotary_sieve, rotary_pump, borehole_rig, steam_lab, bellows, steam_assembler.

**Why integers.** The same shaft speeds on host, client and any worker order.

**Do not** put floats in `rotation.*`, `rotationparts.*` or `rotationplot.*`; world floats are converted in
`rotationsources.cpp` only.

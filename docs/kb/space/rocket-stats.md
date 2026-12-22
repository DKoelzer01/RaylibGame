---
id: space.rocket-stats
title: Rocket parts data and the launch checklist (Rocket_Stats)
kind: subsystem
area: space
topics: [rocket, parts, data, checklist]
sources: [src/space/rocket.cpp:Rocket_Stats, src/space/rocket.cpp:Load, src/engine/plots.h:IsRocketPart, resources/data/ship_parts.txt, src/space/rocket.h:RocketStats]
paths: [src/space/rocket.cpp, resources/data/ship_parts.txt, src/engine/plots.h, src/space/deltav.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 fact-check
status: reviewed
---
**Data file** `resources/data/ship_parts.txt`, read by `Load()` in rocket.cpp. Four line forms:
- `item | mass kg | thrust kN | isp s | fuel kg | text` (at least 5 columns; thrust is stored in N);
- `material <item> <kg>`: mass of one 0.5 m cell of a building material;
- `fuel <item> <kg>`: fuel per item (`rocket_fuel` = 100 kg). `Load()` ignores the item id and keeps one global
  value; `Rocket_LoadFuel` takes only the item "rocket_fuel". A second fuel line overwrites the first;
- `heat <item> <C>`: the temperature a part stands (default 900 C).

Current values: rocket_engine 600 kg, 120 kN, isp 300 s; fuel_tank 200 kg, holds 1,500 kg; cockpit 800 kg;
guidance_computer 100 kg; landing_leg 60 kg; cabin 900 kg; station_core 700 kg, holds 1,500 kg. Heat limits: `space.rocket-touchdown`.

**Rocket parts** are `PartType::RocketEngine, FuelTank, Cockpit, Guidance, LandingLeg, Cabin, StationCore`
(`IsRocketPart`). Any other part on the plot counts as dead mass: its material mass (default 100 kg) x footprint cells.

**`RocketStats Rocket_Stats(const Plot&, const Planetoid*)`** sums mass, thrust x part health, and fuel capacity.
Damage: an engine, guidance computer or leg counts only while its damage is under 1; a broken tank leaks 2 kg/s x
damage. A cockpit gives 1 seat and 10 minutes of air capacity, a cabin 4 seats and 30 minutes.
- TWR = thrust / (m0 x body `surfaceGravity`) (9.81 m/s^2 with no body).
- delta-v = isp x `kG0` x ln(m0 / dry mass).
- delta-v needed = sqrt(GM / (1.15 R + 30,000 m)) x 1.25 + 150 m/s (700 m/s with no body).

**The checklist** (`RocketStats::missing`, shown to the player): a cockpit, a guidance computer, a rocket engine, a
fuel tank, fuel, TWR under 1.2, delta-v short. `ready` = the list is empty. A take-off from the ground needs
`ready` (`LaunchWanted`); `Rocket_Undock` calls `Launch` without that check (`space.rocket-flight`).

**Loading:** `Rocket_LoadFuel(Plot&, items)` and `Rocket_LoadAir(Plot&, canisters)` (10 minutes of air per
`oxygen_canister`). On foot the player aims at a rocket part within 7 m; Insert loads, Use on a Cockpit or Cabin boards (the
plot needs a cockpit).

Why data: balance changes (mass, thrust, heat limits) are edits to `ship_parts.txt`, not code.

Do not: add a part type to the file without the `PartType` and `IsRocketPart` entry; a line with fewer than 5 columns
is not read as a part.

**Stages are display only.** No decoupler part or separation physics exists. Fuel is one pool per plot (`Plot::fuel`, kg),
not per tank. `Rocket_Stats` splits the stack into stages (`SplitStages`) and shares the loaded fuel by tank capacity
(`ScaleStageFuel`) only to fill `RocketStats::stageDeltaV`. Per-stage fuel in flight would need new per-tank state.

**Stack axis.** A rocket stacks along the plot's +Y (`Part::origin.y`), engines at the bottom; `plot.parts` order is build
order, so sort by `origin.y`. `FlightStep` thrusts along the rocket's `Up()`.

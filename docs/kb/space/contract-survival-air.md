---
id: space.contract-survival-air
title: "Life support: what the rocket and stations tell survival"
kind: contract
area: space
areas: [space, ui-ux]
topics: [survival, air, vacuum, rocket, station]
sources: [src/space/survival.cpp:Survival_StepFor, src/space/rocket.h:Rocket_BreatheAboard, src/space/rocket.h:Rocket_Boarded, src/space/station.cpp:Station_Pressurised, src/space/station.cpp:Station_BreathableAt, src/space/rocket.cpp:Rocket_LoadAir, "#1275", "#1004"]
paths: [src/space/survival.cpp, src/space/rocket.cpp, src/space/station.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 fact-check
status: reviewed
---
`Survival_StepFor` (survival.cpp) decides each step whether a player breathes. Space gives it three answers.

**Space promises:**
- `Rocket_Boarded()`: true while the local player is aboard.
- `bool Rocket_BreatheAboard(dt)`: spends the rocket's loaded air and returns whether any was left.
  `Rocket_AirMinutes()` reads it. Air comes from `Rocket_LoadAir` (10 minutes per `oxygen_canister`; capacity 10
  minutes per cockpit, 30 per cabin) and counts quest event "lifesupport".
- `Station_Is(body)` and `Station_Pressurised(body, worldPos)`: a sealed room at 0.5 atm or more at that point.
- `Station_BreathableAt(worldPos)`: the same for every station within 1 km of the point; no station body needed.

**Survival does:**
- aboard, with breathable air outside or air left aboard: `inLifeSupport`; oxygen, power, health and jetpack fuel
  refill (power stays 0 without a battery pack), no vacuum clock;
- aboard with the air gone: the suit's oxygen drains, but the hull holds pressure: no vacuum clock;
- outside any air: `inVacuum`; a suit without the vacuum rating (`SuitStats::vacuum`) holds 60 s, then loses 4
  health a second, cause "vacuum";
- not in life support or a gas pocket, and `Station_BreathableAt` is true at eye position: breathable, no vacuum.

**Limits to know:** the rocket test is `local && Rocket_Boarded()`: only the local player. Planet air is one global
`world.atmosphere` sphere (centre, radius, `breathableAltitude`), not per body. The station test does not use
`player.nearest`, which is never a station: `NearestPlanetoid` (which `Player::update` uses) skips vehicle bodies,
stations included (`space.gotcha-vehicle-flag`).

**Ruling (#1004, 2026-11-19):** a pressure-seal suit module any suit can fit. Built: `pressure_seal_module` (items.txt,
suit_modules.txt; its recipe cost is marked GUESS).

Put new "is there air here" rules in `Survival_StepFor` next to the station test.

---
id: space.contract-progression-tiers
title: "Space and the tier ladder: quest events, tiers 7-10, tier 8 milestones"
kind: contract
area: space
areas: [space, progression]
topics: [progression, tiers, quests, research, data]
sources: [resources/data/tiers.txt, resources/data/research.txt, src/space/rocket.cpp:Launch, src/space/rocket.cpp:Land, src/space/survival.cpp, src/space/researchgate.cpp:kFinds, "#1276", "#1271", "decisions.md 2026-11-19 to 2026-11-21"]
paths: [resources/data/tiers.txt, resources/data/research.txt, src/space/rocket.cpp, src/space/researchgate.cpp, src/space/survival.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 fact-check
status: reviewed
---
**Who owns what.** The ladder, research (tier 7 rocket nodes in `research.txt`) and their checks are
Progression's (`tiers.txt`, researchgate.cpp). Ruling (decisions.md, 2026-11-19 to 2026-11-21): tiers 8 and up follow Plan 13 and Space writes
them (8 Orbit and Luna, 9 Belt, and a tier 10 since amended, see Target).

**Tiers in `resources/data/tiers.txt` today:**
- 7 Rocketry: tasks get rocket_engine, fuel_tank, guidance_computer, cockpit, rocket_fuel 5; `do lifesupport 1`;
  `orbit`; `do rocket_landed 1`. Milestones: deliver rocket_fuel 100 and titanium_alloy_plate 20; `build
  rocket_on_pad`; `find moon_survey`; `find sounding_rocket`.
- 8 Orbit and Luna: `visit ring`, `visit moon`, get anorthite 16 and helium3 2. Milestones: deliver anorthite 16,
  `build rocket_on_pad`, `find luna_sample`.
- 9 The Belt: get nickel_iron_ore, platinum_ingot, iridium_ingot, superconductor. No milestones.
- 10 First wave: place fusion_reactor and mass_driver, get launched_capsule. No milestones.

**Space promises (events the ladder reads):** `QuestBook_Count` with "launch" (`Launch`; undocks count too),
"rocket_landed" (`Land`), "lifesupport" (air loaded), "station" (deployed), "dock". `Objectives_Update` (survival.cpp)
sets `reachedOrbit` when aboard with telemetry periapsis above `kRocketOrbitAltitude` (40,000 m, rocket.h), `visitedMoon` within 2 radii of a
`BodyKind::Moon`, `visitedRing` within 2 radii of any asteroid that is not the start body. "lifesupport" counts
canisters loaded (`Rocket_LoadAir`), not minutes.

**Progression promises:** milestone kinds are a fixed set: deliver, build, find, `core` (the tier's core research
done, no argument; #3836) and the civ kinds (settlers-housed, room-role, settlers-fed, needs-met, settlers-working,
caravan-trades, mill-fed, harvest). `build` accepts only lab_node, throughput and rocket_on_pad; `find` ids come from
the list `kFinds` in researchgate.cpp (coal_seam, crystal_sample, vent_sample, seafloor_survey, moon_survey,
sounding_rocket, luna_sample). Milestones are allowed on tiers 3 to 8; on another tier they need the indented
`gate | milestones` switch line (#3770 step 1, #3836), except a tier below 3 whose lines are all CIV. An unswitched
tier 3 to 8 milestone needs a deliver, a build and a find line; a switched tier opens on N of any mix of lines
(`space.gotcha-milestone-tiers`).

**Target:** the ruling, as amended (decisions.md "Other planets: waves and tier line-up", 2026-12-11): from tier 10
the tiers no longer name bodies.

Do not: rename a quest event string or a tier task id without Progression; add a milestone line with a `find` id that
`kFinds` lacks.

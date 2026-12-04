---
id: space.contract-progression-tiers
title: Space and the tier ladder: quest events, tiers 7-10, tier 8 milestones
kind: contract
area: space
areas: [space, progression]
topics: [progression, tiers, quests, research, data]
sources: [resources/data/tiers.txt, resources/data/research.txt, src/space/rocket.cpp:Launch, src/space/rocket.cpp:Land, src/space/survival.cpp, src/space/researchgate.cpp:kFinds, "#1276", "#1271", "decisions.md 2026-11-19 to 2026-11-21"]
paths: [resources/data/tiers.txt, resources/data/research.txt, src/space/rocket.cpp, src/space/researchgate.cpp, src/space/survival.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Who owns what.** The ladder, research (tier 7 rocket nodes in `research.txt`) and their checks are
Progression's (`tiers.txt`, researchgate.cpp). Ruling (decisions.md, 2026-11-19 to 2026-11-21): tiers 8 and up follow Plan 13 and Space writes
them (8 Orbit and Luna, 9 Belt, 10 Tempest and fusion).

**Tiers in `resources/data/tiers.txt` today:**
- 7 Rocketry: tasks get rocket_engine, fuel_tank, guidance_computer, cockpit, rocket_fuel 5; `do lifesupport 1`;
  `orbit`; `do rocket_landed 1`. Milestones: deliver rocket_fuel 100 and titanium_alloy_plate 20; `build
  rocket_on_pad`; `find moon_survey`; `find sounding_rocket`.
- 8 Space: `visit ring`, `visit moon`. No milestones.
- 9 Fusion: anorthite, helium3 (centrifuge from regolith), nickel_iron_ore, platinum_ingot, superconductor,
  fusion_reactor. 10 Mass driver.
These do not yet match Plan 13's tier names.

**Space promises (events the ladder reads):** `QuestBook_Count` with "launch" (`Launch`; undocks count too),
"rocket_landed" (`Land`), "lifesupport" (air loaded), "station" (deployed), "dock". `Objectives_Update` (survival.cpp)
sets `reachedOrbit` when aboard with telemetry periapsis above 35,000 m, `visitedMoon` within 2 radii of a
`BodyKind::Moon`, `visitedRing` within 2 radii of any asteroid that is not the start body.

**Progression promises:** milestone kinds are a fixed set. `build` accepts only lab_node, throughput and
rocket_on_pad; `find` ids come from the list `kFinds` in researchgate.cpp (coal_seam, crystal_sample, vent_sample,
seafloor_survey, moon_survey, sounding_rocket). `ResearchGate_ValidateMilestones` wants a build and a find line for a
tier with milestones (#1276) and reports an unknown id as an error.

**Why tier 8 has no milestone:** it needs a new build or find id, which is a change in researchgate.cpp, i.e. a
ladder change with Progression (#1276).

Do not: rename a quest event string or a tier task id without Progression; add a milestone line with an id that
`kFinds` lacks.

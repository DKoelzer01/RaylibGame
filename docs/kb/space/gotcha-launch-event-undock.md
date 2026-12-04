---
id: space.gotcha-launch-event-undock
title: The "launch" quest event also counts undocks and failed launches
kind: gotcha
area: space
topics: [rocket, quests, launch, station, progression]
sources: [src/space/rocket.cpp:Launch, src/space/rocket.cpp:Rocket_Undock, src/space/rocket.cpp:LaunchWanted, resources/data/tiers.txt]
paths: [src/space/rocket.cpp, resources/data/tiers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Trap:** `QuestBook_Count("launch")` is the first line of `Launch` in rocket.cpp, before its null checks. `Launch`
is also what `Rocket_Undock` calls, and what any throttle does while docked: a station has `surfaceGravity` 0, so
`LaunchWanted` is true for any thrust.

**How it shows:** a "launch" counter goes up on every undock and on a `Launch` call that then returns early. A task
`do launch 3` would be met by docking and undocking three times.

**Today:** no line of `resources/data/tiers.txt` uses `do launch`; tier 7 uses `do lifesupport 1`, `orbit` and
`do rocket_landed 1` (`space.contract-progression-tiers`).

**What to do:** a spec that adds a "launches from the ground" task or statistic first moves the count behind the
checks and skips it when the pad body is a station (`Station_Is`), or uses a new event name. Do not rename "launch"
without Progression.

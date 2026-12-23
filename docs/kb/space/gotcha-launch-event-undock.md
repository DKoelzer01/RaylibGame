---
id: space.gotcha-launch-event-undock
title: The "launch" quest event also counts undocks
kind: gotcha
area: space
topics: [rocket, quests, launch, station, progression]
sources: [src/space/rocket.cpp:Launch, src/space/rocket.cpp:Rocket_Undock, src/space/rocket.cpp:LaunchWanted, resources/data/tiers.txt]
paths: [src/space/rocket.cpp, resources/data/tiers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 kbs2
status: reviewed
---
**Trap:** `Launch` in rocket.cpp counts `QuestBook_Count("launch")` for a station as for the ground. `Rocket_Undock`
calls `Launch`, and so does any throttle on a ready docked rocket: a station has `surfaceGravity` 0, so
`LaunchWanted` is true for any thrust. A `Launch` that returns early (no pad body or plot, or a moving drive on the
plot) is not counted.

**How it shows:** a "launch" counter goes up on every undock. A task `do launch 3` would be met by docking and
undocking three times.

**Today:** no line of `resources/data/tiers.txt` uses `do launch`; tier 7 uses `do lifesupport 1`, `orbit` and
`do rocket_landed 1` (`space.contract-progression-tiers`).

**What to do:** a spec that adds a "launches from the ground" task or statistic first skips the count when the pad
body is a station (`Station_Is`), or uses a new event name. Do not rename "launch"
without Progression.

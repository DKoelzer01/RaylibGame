---
id: space.station-air
title: Station air: rooms by flood fill, hatches and airlocks
kind: subsystem
area: space
topics: [station, air, rooms, hatch, airlock, survival]
sources: [src/space/stationvolumes.h:Station_FindRooms, src/space/stationvolumes.h:PartPassesAir, src/space/stationvolumes.h:Station_CarryPressure, src/space/station.cpp:Station_Pressurised, src/space/buildtool.cpp:Station_ToggleHatch, src/engine/plots.h:HatchOpen, src/space/survival.cpp:Survival_StepFor, "#1275"]
paths: [src/space/stationvolumes.h, src/space/station.cpp, src/space/buildtool.cpp, src/engine/plots.h, src/space/survival.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 1223afdc Space
status: reviewed
---
**Rooms.** `Station_FindRooms(const Plot&)` flood-fills (6-connected) from a shell one cell outside the plot's
occupied box. Empty cells the fill cannot reach are rooms: `AirRoom { cells, volume, seed, members }`, volume = cells
x `kCellSize`^3.

**What seals.** A cell blocks air when its part's shape fills the cell (or it is a shut door), the part is not in
`PartPassesAir`, and `Plot::damage` of the part is under 1. `PartPassesAir` lets air through: Cable, Conveyor, Pipe,
Outlet, Torch, Ladder, Fence, a non-solid Gate, an open hatch, Shaft, Lever. So a cable through a wall leaks (unit
test `StationRooms.AWireThroughAWallLeaks`), and a destroyed wall stops holding air.

**Pressure.** `Station_Pressurised(Planetoid&, DVec3 worldPos)` is true when the position is in a room at 0.5 atm or
more. Rooms are rebuilt lazily, inside this call, when `plot->version` changed since the last call
(`space.gotcha-rooms-lazy-rebuild`); `Station_CarryPressure(before, beforeP, now, fresh)` gives each
new room the member-weighted mean of the old pressures, with cells that were outside counting as vacuum. Result: a
breach empties the room at once, and a patched room stays empty. The first scan starts at 1 atm. There is no way to
refill a room: nothing else writes the room pressures in station.cpp.

**The player.** In `Survival_StepFor`, when `player.nearest` is a station and `Station_Pressurised` is true at eye
height, the air is breathable and the vacuum clock is 0.

**Doors.** `PartType::Hatch` and `PartType::Airlock` (`IsHatchType`); bit 0 of `Part::material` = open. `int
Station_ToggleHatch(Plot&, int partIndex, std::vector<PartEdit>* edits = nullptr)` returns 1 opened, 0 shut, -1 not a
hatch, -2 interlocked. An Airlock will not open while another open Airlock is within `kAirlockInterlock = 3.0 m`.
Joined players send machine action `kMachineActToggleHatch` (18, machineact.h); the host refuses with "Interlocked: the other door of the lock is open".
Recipes (`recipes.txt`): hatch = 4 iron_plate (GUESS cost), airlock = 1 hatch + 2 iron_plate; neither has a line
in `recipe_unlocks.txt` (what gates them is not checked: ask Progression). An open door draws nothing: the plot
mesh and the art model both skip it (`HatchOpen` in machinemodels.cpp), so the doorway is empty.

Why a flood fill: rooms come from what the player built, with no room objects to keep in step.

Do not: use `StationAir` for game behaviour (`space.gotcha-stationair-unwired`); expect air in a save (rooms load at
1 atm, `space.contract-saves`).

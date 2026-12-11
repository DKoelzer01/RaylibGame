---
id: space.recipe-add-part-type
title: How to add a rocket or station part type (the Hatch as the worked example)
kind: recipe
area: space
topics: [parts, enum, multiplayer, protocol, data, station, rocket]
sources: [src/engine/plots.h:PartType, src/engine/plots.cpp:kPartSaveNames, src/engine/plots.cpp:PartName, src/engine/plots.cpp:PartCostItem, src/engine/netproto.h:NetPart, src/engine/netproto.h:kNetProtocol, tools/ci/protocol_reservations.txt, src/space/stationvolumes.h:PartPassesAir, src/space/machinemodels.cpp, resources/data/items.txt, resources/data/recipes.txt, resources/data/ship_parts.txt, "#1275", "#2790"]
paths: [src/engine/plots.h, src/engine/plots.cpp, src/engine/netproto.h, tools/ci/protocol_reservations.txt, src/space/stationvolumes.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 1223afdc Space
status: reviewed
---
What the Hatch and Airlock (#1275, PR #2790) touched, in the order to do it. A part type is a manual change over
several files with a protocol number: not a code_worker chunk.

1. **Reserve the protocol number first.** Add the next number to `tools/ci/protocol_reservations.txt` in the PR
   (the hatch line: `88 | <branch> | #1275 | Hatch and Airlock part types in NetPart`). A static check enforces it.
   Why: `NetPart::type` is the enum number (`space.invariant-append-only-kinds`).
2. **`src/engine/plots.h`:** the new value directly before `PartType::Count`, with a comment saying what
   `Part::material` means for it (the hatch: bit 0 = open). Add a predicate if code will ask for it (`IsHatchType`,
   `HatchOpen`). A rocket part also needs its own term in `IsRocketPart`.
3. **`src/engine/plots.cpp`,** every table and switch over part types: `kPartSaveNames` (a `static_assert` fails the
   build if it is missing), `PartName`, `PartCostItem` (the item that places it), and the colour, pattern and shape
   switches further down (the hatch shares the Fence and Gate board shape).
4. **`src/engine/netproto.h`:** set `kNetProtocol` to the reserved number and add a line to its history comment.
5. **Data:** the item in `resources/data/items.txt`, its recipe in `recipes.txt` (mark a guessed cost `GUESS`); a
   rocket part also gets its mass line in `ship_parts.txt` (`space.rocket-stats`).
6. **Behaviour:** for a station part decide whether it holds air: a part whose shape fills its cell seals unless it
   is listed in `PartPassesAir` (`space.station-air`). A part the player clicks is added to the build tool's
   interactable test (buildtool.cpp) and, for joined players, gets a machine action (machineact.h).
7. **Art:** the part draws as its plot-mesh shape until Art supplies a model (`model part:<item>` in
   `resources/data/models.txt`). Ask Art; do not wait for it.
8. **Tests:** a unit test beside the code (the hatch: `DungeonEdits.HatchTogglesOpenAndShutAndTheClientFollows`,
   `StationRooms.AShutHatchHoldsAirAnOpenOneLeaks`) and a scenario (`space/station-hatch`).

Check: hosted CI builds both platforms and runs the static checks; the join tests on the runner catch a protocol
slip.

Do not: insert the value in the middle; reuse another type's `material` meaning without writing it in plots.h;
skip the reservation because "only a part was added".

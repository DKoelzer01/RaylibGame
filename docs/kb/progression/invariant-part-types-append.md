---
id: progression.invariant-part-types-append
title: New part types go at the end of PartType
kind: invariant
area: progression
topics: [parts, multiplayer, saves, protocol]
sources: [src/engine/plots.h:PartType, src/engine/plots.h:IsMachine, src/engine/plots.cpp:PartPalette_V13Line, src/engine/netproto.h:NetPart, src/engine/saveversion.h:kSaveVersion, src/engine/savemigrate.cpp, tools/ci/protocol_reservations.txt, "#1881"]
paths: [src/engine/plots.h, src/engine/plots.cpp, src/engine/netproto.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d98 coordinator-15
status: reviewed
---
A new `PartType` is added at the end of the enum in `src/engine/plots.h`, just before `Count`, with its name at the same place in `kPartSaveNames` (`plots.cpp`; a `static_assert` checks the
count).

**Why, as of staging:**
- The network sends the enum **number**: `NetPart{uint8_t type, ...}` (`src/engine/netproto.h`). Every new type takes
  a protocol file (`src/engine/protocol/`, `core.versioned-numbers`).
- `IsMachine`, `IsRotationPart`, `IsMultiblockPart`, `IsRocketPart` are **enum ranges** (`t >= PartType::TripHammer &&
  t <= PartType::InfusionCoil`). A type inserted inside a range silently joins that group (a machine, for `IsMachine`).
- Saves do not depend on the order: since `kSaveVersion` 14 a `part_palette` line maps saved numbers to names
  (#1881 (name palette in the world save)). `plots.h` says a type "may be added anywhere": true for saves only.
  Never edit `PartPalette_V13Line` (the frozen 84-name order for v13 saves).

**If broken:** parts silently change behaviour (a non-machine inside a machine range); v13 saves load wrong parts if
the frozen line is touched.

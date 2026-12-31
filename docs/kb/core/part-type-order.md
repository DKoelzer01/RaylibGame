---
id: core.part-type-order
title: New PartType values are appended before Count; never reorder or remove
kind: invariant
area: core
areas: [core, progression, ui-ux]
topics: [parts, saves, protocol, enum-order]
sources: [src/engine/plots.h:PartType, src/engine/plots.h:PartSaveName, src/engine/plots.h:PartPalette_Map, src/engine/plots.cpp:kPartSaveNames, src/engine/netproto.h:NetPart, src/engine/saveversion.h:kSaveVersion, src/space/hostserver.cpp, "CLAUDE.md Part/type order", "#1881"]
paths: [src/engine/plots.h, src/engine/plots.cpp, src/engine/netproto.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
`enum class PartType : uint8_t` (src/engine/plots.h) ends `..., Hatch, Airlock, Count` at b5be3c6c. A new type goes
**last, just before `Count`** (CLAUDE.md).

What depends on the numbers:
- **Network:** `NetPart::type` is the raw `uint8_t` (netproto.h); the host only refuses `type >= Count`
  (hostserver.cpp). A client does not check at all: its `NetMsg::PlotEdit` handler (netclient.cpp) casts
  `(PartType)e.part.type` and applies it, so only the equal `kNetProtocol` keeps both sides on one enum. Each new
  type adds a protocol file (`src/engine/protocol/`, `core.versioned-numbers`).
- **Range predicates** in plots.h (`core.gotcha-part-range-predicates`).
- **Saves: no longer.** Since save version 14 (#1881) the world file has a `part_palette` line of names
  (`PartSaveName`, the enum spelling); part lines still hold numbers, read through that palette
  (`PartPalette_Map`). Version 13 saves use the frozen `PartPalette_V13()` order. Enum comments saying "saved by
  index" (at `LvLab`, `Lever`) are stale.

Never change a name in `kPartSaveNames` (old saves lose the part); never remove a type. `Count` also marks a removed
part (`core.gotcha-removed-part-is-count`).

If broken: host and client disagree on what a part is; machines change kind (`IsMachine`).

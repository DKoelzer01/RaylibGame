---
id: space.invariant-append-only-kinds
title: New PartType and BodyKind values go at the end (the network sends the enum number)
kind: invariant
area: space
topics: [parts, bodykind, saves, multiplayer, enum]
sources: [src/engine/netproto.h:NetPart, src/space/hostserver.cpp:ToNet, src/space/hostserver.cpp:ToPart, tools/ci/protocol_reservations.txt, src/engine/bodies.h:BodyKind, src/engine/bodies.cpp:FormatBodyDef, src/engine/plots.h:PartType, src/engine/plots.h:IsRocketPart, src/engine/saveversion.h:kSaveVersion, src/engine/world.cpp:WorldFingerprint, "CLAUDE.md#Sessions and coordination", "#1881", "#1275"]
paths: [src/engine/plots.h, src/engine/netproto.h, src/space/hostserver.cpp, src/engine/bodies.h, src/engine/saveversion.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 1223afdc Space
status: reviewed
---
**Rule:** a new part type goes directly before `PartType::Count` (the last two today: `Hatch`, `Airlock`) and takes
a new `kNetProtocol` number (83 the shrine, 88 the hatch).

**What depends on the order:**
- The network: `NetPart::type` is a `uint8_t` holding the enum number (`ToNet` / `ToPart` in hostserver.cpp,
  netclient.cpp). No name table crosses the wire. The byte allows 256 types; there are 84.
- Saves do NOT since `kSaveVersion` 14 (#1881): a `part_palette` line maps saved numbers to names.
- `BodyKind { Asteroid, Planet, Moon, Ring, Star }` is saved and sent as a word (`FormatBodyDef`); its number is
  hashed into `WorldFingerprint`, so an inserted kind makes old and new builds refuse to join.

`IsRocketPart` is the range `RocketEngine..LandingLeg` plus `Cabin` and `StationCore`: a new rocket part needs its
own term.

If broken: host and client read different part types, silently. Steps: `space.recipe-add-part-type`.

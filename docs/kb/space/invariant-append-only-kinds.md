---
id: space.invariant-append-only-kinds
title: New PartType and BodyKind values go at the end (enum numbers are sent or hashed)
kind: invariant
area: space
topics: [parts, bodykind, saves, multiplayer, enum]
sources: [src/engine/netproto.h:NetPart, src/space/hostserver.cpp:ToNet, src/space/hostserver.cpp:ToPart, tools/ci/protocol_reservations.txt, src/engine/bodies.h:BodyKind, src/engine/bodies.cpp:FormatBodyDef, src/engine/plots.h:PartType, src/engine/plots.h:IsRocketPart, src/engine/saveversion.h:kSaveVersion, src/engine/world.cpp:WorldFingerprint, "CLAUDE.md#Sessions and coordination", "#1881", "#1275"]
paths: [src/engine/plots.h, src/engine/netproto.h, src/space/hostserver.cpp, src/engine/bodies.h, src/engine/saveversion.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b fact-check
status: reviewed
---
**Rule:** a new part type goes directly before `PartType::Count` and adds a protocol file under
`src/engine/protocol/` (`core.versioned-numbers`).

**What depends on the order:**
- The network: `NetPart::type` is a `uint8_t` holding the enum number (`ToNet` / `ToPart` in hostserver.cpp,
  netclient.cpp). No name table crosses the wire. The byte allows 256 types; there are 141.
- Saves do NOT since `kSaveVersion` 14 (#1881): a `part_palette` line maps saved numbers to names.
- `BodyKind { Asteroid, Planet, Moon, Ring, Star }` is saved and sent as a word (`FormatBodyDef`); its number is
  hashed into `WorldFingerprint`, so an insert that shifts a body's kind number makes old and new builds refuse to join.

`IsRocketPart` is the range `RocketEngine..LandingLeg` plus `Cabin` and `StationCore`: a new rocket part needs its
own term.

If builds with different part orders share a protocol number, host and client read different part types. Steps: `space.recipe-add-part-type`.

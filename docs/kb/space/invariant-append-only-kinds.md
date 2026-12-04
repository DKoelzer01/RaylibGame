---
id: space.invariant-append-only-kinds
title: New PartType and BodyKind values go at the end (network ids and the join fingerprint, not saves)
kind: invariant
area: space
topics: [parts, bodykind, saves, multiplayer, enum]
sources: [src/engine/bodies.h:BodyKind, src/engine/bodies.cpp:FormatBodyDef, src/engine/plots.h:PartType, src/engine/plots.h:IsRocketPart, src/engine/saveversion.h:kSaveVersion, src/engine/world.cpp:WorldFingerprint, "CLAUDE.md#Sessions and coordination", "#1881", "#1275"]
paths: [src/engine/plots.h, src/engine/bodies.h, src/engine/saveversion.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 space-verify
status: draft
---
**Rule (CLAUDE.md):** new part types go directly before `PartType::Count`; the last two today are `Hatch` and
`Airlock` (#1275, Plan 13 step 3: stations v2).

**What depends on the order:**
- Network part ids go by enum position (CLAUDE.md; not re-read in the net code here).
- Saves do NOT since `kSaveVersion` 14 (#1881, name palette in the world save): a `part_palette` line maps saved
  numbers to part names. Still append.
- `BodyKind { Asteroid, Planet, Moon, Ring, Star }`: saves and join data write the kind as a word (`FormatBodyDef`).
  Its number is only hashed into the world fingerprint (world.cpp): inserting a kind makes old and new builds refuse
  to join.

`IsRocketPart` is the range `RocketEngine..LandingLeg` plus `Cabin` and `StationCore`: a new rocket part needs its
own term.

If broken: host and clients disagree on part types, with no loud failure. Changed messages also need a
`kNetProtocol` number (`space.contract-multiplayer`).

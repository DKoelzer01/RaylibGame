---
id: core.player-move-speed
title: Player move speed: walkSpeed x statusSpeed x one surface factor; no surface-speed table exists
kind: subsystem
area: core
topics: [player, movement, speed]
sources: [src/engine/player.h:walkSpeed, src/engine/player.cpp, "#799", "#3981"]
paths: [src/engine/player.cpp, src/engine/player.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 0f6ba701 kb-core-infra-deferred-3893c
status: draft
---
Player horizontal ground speed is `walkSpeed * statusSpeed` times one surface factor (src/engine/player.cpp, the line carrying the "wading is slow" comment, :501). `walkSpeed` and `statusSpeed` are floats on the player struct (src/engine/player.h); `statusSpeed` is set by Combat_Step for status effects (#1215). Exactly one surface factor exists: in water, a hard-coded literal multiplier on the same line - the value lives in that line, not in a named constant (#1215). Jump velocity multiplies `walkSpeed * statusSpeed` with no surface factor (player.cpp:538). No surface-type speed table exists anywhere in src/engine (no speedMult or surfaceSpeed symbol): a road or floor surface speed (#3981 Q7) would either extend this multiplication or add a new factor, with the in-water factor as the existing precedent.

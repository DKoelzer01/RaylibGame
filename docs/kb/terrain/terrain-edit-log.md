---
id: terrain.terrain-edit-log
title: The terrain-edit log (step 1: record only)
kind: subsystem
area: terrain
topics: [edits, journal]
sources: ["src/engine/terrainjournal.h:TerrainEditLog", "src/engine/world.cpp:NoteTerrainEdits", "#3343", "PR #3387"]
paths: [src/engine/terrainjournal.h, src/engine/terrainjournal.cpp, src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 kb-new-cards-core-build
status: draft
---
`Planetoid::editLog` (`TerrainEditLog`) holds a ring of 1024 numbered `EditRecord`s per body (kCapacity is a GUESS, memory
unmeasured): revision from 1 per run, cause, stroke count, body-local box, sim time, up to 64 sorted delta-chunk keys
(`chunksTruncated` when cut). One record per `ApplyTerrainEdits` call, per successful `PublishTerrainFold` and per
`Region_Install` (region box, no chunk list). Main thread only, not saved, not sent. A reader keeps an `EditCursor` (`head()`
= from now, `tail()` = all kept) and calls `log.read(cursor, visit, maxRecords)`; `EditRead.lost` is nonzero when it was
overrun (count of lost revisions) or its cursor is ahead of the log (1 = resync): then it rebuilds from `p.edits`, which is
always current. `EditCause` is append-only; every call site still records `Unknown` (cause tags are a follow-up on #3343).
Step 1 has no readers: the light grid and collision cache still compare snapshot pointers (unverified since 2026-12-09).
Not covered: load-time paths (NetClient_LoadCache in src/space/netclient.cpp installs the join cache with p->edits = d and no EditRecord, so a client log reader misses the join-cache install), ring-rock promote/demote, bench code that sets `p.edits` directly.
`World_EditRevision(body)` gives the last revision. Tests: `TerrainEditLog.*`, scenario `terrain/edit-log`.

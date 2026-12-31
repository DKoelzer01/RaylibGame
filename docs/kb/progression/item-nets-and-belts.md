---
id: progression.item-nets-and-belts
title: Item transport - cell conveyors (item nets) and thin belts
kind: subsystem
area: progression
topics: [factory, belts, conveyors, multiplayer]
sources: [src/engine/beltsim.h, src/engine/beltsync.h, src/engine/factory.cpp:StepBelts, src/space/belttool.h, resources/data/conduits.txt, "#1735", "#2051", "#2054", "#1498", "decisions.md 2026-11-23"]
paths: [src/engine/beltsim.cpp, src/engine/beltsim.h, src/engine/beltsync.cpp, src/engine/factory.cpp, src/space/belttool.cpp, resources/data/conduits.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-D
status: reviewed
---
Two transports exist side by side on staging.

**Cell conveyors (item nets).** Connected conveyor cells form a net between machines and chests. Each tick the net gains
credit at `kConveyorItemsPerSecond` (8 items per second, at most 2 s banked) and moves items round robin (`rr`) from outputs to
machines that want them. Chest-to-chest moves are skipped. A net whose pass moved nothing sleeps until one of its machines changes. Items with
instance data are never moved (#1498 (conveyors could copy an item with data out of a chest)).

**Thin belts** (#1735 (conveyors as thin tiles on the conduit sub-grid)). A belt run is a polyline on the conduit
sub-grid (`Plot::belts`, laid with the belt tool, `src/space/belttool.h`: points in 1/8-cell slots, x and z even).
`BuildBelts` turns runs into `BeltLine`s and `StepBelts` steps them last in `TickPlot`.
- Positions are integers in 1/64 cell: `kBeltSub = 8` units per slot, items at least `kBeltGap = 16` apart (a quarter
  cell, 4 items per cell). A line stores each item's gap to the one ahead (`BeltItem{item, gap}`), so a packed line
  costs nothing to step and can sleep (`asleep`).
- Speed comes from `conduits.txt`: `belt basic | speed 6` = 6/64 cell per tick = 1.875 cells/s = 7.5 items/s (GUESS,
  accepted, decisions.md 2026-11-24 block).
- A line ends in a sink (a machine or chest port) or on another belt (a side merge).
- One lane; players never ride belts; a changed belt gives its items back.

**Multiplayer.** A client replays belts itself: the server sends `BeltSyncSnapshot` and `BeltSyncStep`s
(`Factory::WatchBelts`, `BeltSnapshot`, `BeltSteps`); `BeltReplica` steps at 20 per second, 4 steps behind
(`kPlayout`), and `Belt_PlotChecksum` (FNV-1a) detects drift (it covers each line's id, item count and each item's (id, gap), not `asleep`: a test of wake state asserts `asleep` itself); `BeltClient` asks for a new snapshot at most once per 1.0 s per plot and forgets a
plot after 5.0 s without a message. Test: `Factory.AClientsBeltReplicaMatchesThePlotEveryStep`.

`beltsim.h` still says "no game code calls it yet": stale (`progression.gotcha-stale-header-comments`).

**Do not** use floats in `beltsim.*` (integer-only list), or let a belt carry items with data or fluid items.

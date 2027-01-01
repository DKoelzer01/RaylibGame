---
id: progression.factory-thread-and-tick
title: The factory thread and what one tick does
kind: subsystem
area: progression
topics: [factory, threads, determinism]
sources: [src/engine/factory.cpp:SimLoop, src/engine/factory.cpp:TickPlot, src/engine/factory.cpp:ApplyLayout, src/engine/factory.h:Sync, "#997", "#1524", src/space/main.cpp, src/engine/factory.cpp:Factory::StatsView, "#5118"]
paths: [src/engine/factory.cpp, src/engine/factory.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-D
status: reviewed
---
The factory runs on its own thread (`SimLoop` in `src/engine/factory.cpp`), one tick per granted credit, 20 ticks per
second of game time (`kTicksPerSecond = 20`).

**One tick, in order:**
1. Commands from the main thread: reset, plot moves, layouts (`ApplyLayout`), near points (`SetNear`), item messages
   (insert, extract, seed, take, fuel, water, fire, crank, strike, mode or pick, cache spend).
2. Per plot: rotate the near buckets, `UpdateMode`, `AdvanceSummary` (every 10 s, staggered), and the step size `StepOf`.
3. `GrantDeposits()`: serial, drills sorted by body, plot, part.
4. `TickPlots`: `TickPlot` for every plot due this tick; on several threads only when those plots hold at least `kParallelMinMachines` (800) machines.
5. Statistics roll once a second; views are published; the tick counter goes up.

**`TickPlot`, in order:** `MbDemand` -> `RotationStep` -> power nets -> `MbTakePower` -> `MbStep` -> publish cache lock charges (they charge in the power step) ->
machines -> status ticks -> wake nets and belts of changed machines -> conveyor item nets -> `StepBelts`.

**Main thread side.** `Factory::Sync(Scene&)` runs every frame (main.cpp) and hands finished results to the inventory.
It iterates every plot of every planetoid (`PlotKey` string, the plot's `version` and a hash of its formed list against
`sentLedger`), and a changed plot rebuilds its entire `LayoutMsg`: a loop over ALL of its parts
(`Plot::Footprint`, `RotationPlot_Describe`, `depositBelow` per drill) plus `Multiblock_Members` per formed structure —
O(plot parts) per edit on the main thread, so one huge plot pays O(total parts) per edit (#3564). Measured by the zone
'factory layout' (the PROFILE_SCOPE in the rebuild branch of Factory::Sync) and the counter Factory_LayoutStats().layoutPartsScanned
(struct FactoryLayoutStats in src/engine/factory.h, incremented once per part the scan looks at, #3564). The message is
consumed off-thread (`SimLoop` swaps `layoutQueue`, then `ApplyLayout`) — out of frame timing, but competing for CPU. `LayoutMsg` is host-internal: it lives in an anonymous namespace in src/engine/factory.cpp above `Factory::Sync`, so its only consumers are in that file; it appears in neither netproto.h nor the save format, so changes to it cannot affect kNetProtocol or saves. Clients receive `MsgMachineView` (`MachineView`) and belt-sync messages (`MsgBeltSnapshot`, `MsgBeltSteps`) instead (src/engine/netproto.h).

**Layout edits are not periodic.** `ApplyLayout` runs only from the layout queue when the player edits a plot; layout-derived sim state is rebuilt only on those edits (belts by `BuildBelts`, `src/engine/factory.cpp`, which takes runs of kind Belt or Tube), and a machine's contents may be refunded or dropped across a rebuild.

**Locks.** `simMutex` (sim state, held for a tick), `queueMutex` (main-to-sim queues), `viewMutex` (views and results).

The sim thread holds `simMutex` for a whole tick, so a main-thread read that locks it can stall the frame. Publish a plain
copy under `viewMutex` and read that: `Factory::Stats` copies the published `stats`, and `Factory::StatsView` reads a
`StatsSnap` made at each stats roll and on a reset (#5118). Several calls still lock `simMutex` (for example `ReadFluids`, `MoveFluids`, `SetVariant`); do not add one to a
per-frame path.

**Why.** A fixed order with per-plot state gives the same result on one worker or four, and on host and client.

**Do not.**
- Do not call `Factory::View()` for many machines: it follows one machine at a time. Use `Factory::Working`,
  `WatchMany`/`Watched`, `WorkingParts`.
- Do not keep item ids across runs: `Tables::item()` interns names per process; saves and the wire use names.
- Do not add work between plots inside `TickPlot`: anything shared goes in a serial phase like `GrantDeposits`.

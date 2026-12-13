---
id: core.sim-clock
title: Gameplay runs in fixed 60 Hz steps: SimTime and PlayerInput, never the wall clock or IsKey
kind: subsystem
area: core
areas: [core, ui-ux]
topics: [time, determinism, multiplayer, input]
sources: [src/engine/simclock.h, src/engine/world.h:GameFrameTime, src/engine/world.h:WorldTime, src/engine/playerinput.h:PlayerInput, src/space/playersession.h:PlayerSession, "docs/notes/architecture.md Multiplayer phase 1", "#315", "#2734"]
paths: [src/engine/simclock.h, src/engine/world.h, src/engine/playerinput.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
**The clock** (src/engine/simclock.h)
- `kSimHz = 60`; `SimDt()` = 1/60 s; `SimTick()` = steps run since start; `SimTime()` = `gSimTick / 60` (seconds).
- Each frame main.cpp passes `GameFrameTime()` to `SimClock_BeginFrame`, runs the gameplay block as many times as it
  returns, and calls `SimClock_EndStep()` after each.
- At most `kSimMaxSteps = 6` steps a frame: a hitch drops the rest (`gSimDropped` counts the dropped seconds, #2734).
- Dropped steps make `gSimTick` diverge between machines: every consumer stamped from `SimTime()`/`SimTick()` drifts with it (fluid ticks derive from `SimTime()`: `floor((SimTime() - gLockstepOrigin) / kTickSeconds)`, fluid.cpp). The determinism guards run single-process at a fixed frame time, so they cannot catch cross-machine divergence: lockstep needs zero dropped steps or a deterministic re-anchor (`LockstepAnchor`, fluid.cpp).
- `SimAlpha()` (0..1) is how far the frame is into the next step; the camera interpolates the player by it.
- The player's 120 Hz collision substeps run inside each step.
- `GameFrameTime()` (world.h) is `gFixedFrameTime` when set (recording, `--fixed-dt`, scenarios), else `GetFrameTime()`.
- `WorldTime()` (world.h): seconds of simulated world time; advances only while playing; saved; synced to clients.
  Body spin and orbits are computed from it (`angle = spinPhase + spin * WorldTime()`, worldtypes.h), so every machine
  with the synced time gets the same pose.

**Rules for gameplay code**
- Timers (cooldowns, AI and spawn intervals, respawn delays) read `SimTime()` / `SimDt()`, never `GetTime()` or
  `GetFrameTime()`. Benches, streaming and UI timing keep `GetTime()` (simclock.h).
- Input comes from `PlayerInput` (src/engine/playerinput.h; `PlayerInput_Step()` inside steps, `PlayerInput_Frame()`
  for per-frame tools), never `IsKey*` / `IsMouse*` (docs/notes/architecture.md). Mouse look is per frame.
- Per-player state lives in `PlayerSession` (src/space/playersession.h); `LocalSession()` is the local one. The quest
  book, tiers, the world and machines are shared, not per player.
- `gNetRole` (net.h, per architecture.md): Offline and Host roll gameplay and world events; a Client applies what the
  host sends.

**Consequences for tests**
- A frame can contain zero sim steps: wait a little after a teleport before reading `grounded` (architecture.md).
- Scenarios run with a fixed 1/60 s frame time and may run many times faster than wall time: waits are on state or sim
  time (`core.gotcha-sim-vs-wall-time`).

Why: multiplayer phase 1 (#315) needs the same steps on host and clients, and recordings must be reproducible.

# Water lockstep netcode plan (#333)

Next lockstep steps for CPU water in MP. Rulings (user 2026-12-12): D1 MP runs the CPU water sim on every machine (GPU sim dropped). D5 a lagging machine is resynced from the host up to 3x/min, then messaged and removed; no lite-water. D6 far-skip (#3757) and quiet bricks (#3756) stay ON in MP with shared deterministic foci: the focus list is every player's position at a stamped tick, not the local player's (user ruling 2026-12-12). PR #4013 (lockstep: far-skip and LOD on quantised sorted shared foci) snaps foci to a 0.25 m lattice (RAYLIBGAME_LOCKSTEP_SHARED_SKIPS, QuantisedFoci fluid.cpp:2874), so peers compute the same FarSkip set from the same foci; the position feed is not designed here (see open questions). D7 no factory lockstep: the factory stays host-run; its water effects are tick-stamped actions.

## (a) Tick-stamped fluid clock

- Host owns the clock: stamp its fluid tick into a periodic server->client FluidStamp {fluidTick, fluidHash} (~1/s + on join; kNetProtocol bump; reserve only when code lands).
- Client keeps a fluid tick counter; on stamp T it steps until counter==T. Catch-up runs missed ticks back-to-back, each tick exactly SubstepScale() substeps (fluid.cpp:97) - unchanged, so state stays bit-identical; a lagging client runs more ticks per frame. Cap per frame like kMaxCatchUp (fluid.cpp:85); ahead: wait.
- Ticks are never dropped (unlike TicksDue, fluid.cpp:89, which carries at most 0.1 s of unspent time and runs off frame time; the stamped clock does not use it): can't keep up -> resync (c), D5. Join/resync: the stamp carries tick + host grid origin; client calls Fluid::LockstepAnchor() (fluid.cpp:4422), then steps to it.

## (b) Fluid::StateHash exchange schedule

- Every 40 fluid ticks (1 s), between ticks after WaitIdle.
- Hashes the whole CPU water state: every site on every loaded body (Fluid::StateHash, fluid.cpp:4885, sorted sites/bricks, order/thread independent). Per-region hashes = later; v1 detects "diverged", resync sends the whole body.
- Brick set: everything the machine simulates (CPU, D1). Not hashed: GPU pool slots, draw/publish state, stats, levelling marks, soil, column records; springs/releases (spring-only desync invisible until extended).
- The stamp carries the host's hash for tick T; each client compares its own; mismatch -> FluidMismatch {tick, localHash} to the host (the only comparer).

## (c) Resync protocol

- Payload: the mismatched body's brick blocks - per site fill, flags, target, shut + the counters StateHash covers (subset of Fluid::Save's lines; Save/Load fluid.cpp:4834,4918 are FILE*-based).
- Rate limit (D5): at most 3 resyncs/min/client; the 4th -> host messages the player and removes them.
- Mid-resync client: stops stepping fluid, receives the blocks, applies between ticks, LockstepAnchor(), resumes at the next stamped tick; keeps simulating players/machines.
- Client >2 s behind the stamp sends FluidResyncWant; host applies the same limit.

## (d) Player edits and sources/sinks as tick-stamped events

- Water-affecting terrain edits: host stamps the fluid tick; clients queue and call Fluid::OnTerrainEdit (fluid.cpp:3997) at exactly that tick (same-tick order = host sequence number). Today: applied on arrival, unstamped.
- Buckets/Take/Pour: client request (like EditRequest); host validates, pays, stamps tick T, broadcasts; all apply at T.
- Sources/sinks and D7 factory effects (pumps, water wheels): the host-run factory emits tick-stamped water actions; same queue.
- One queue per client, applied in (tick, sequence) order.

## (e) Test plan

- Unit (fluid.cpp block; FluidStateHash family exists): snapshot round-trip TEST (blocks -> load -> StateHash equal) + stamped-clock TEST (catch-up same substeps; early client waits).
- Extend water/hash-trace (tests/scenarios/water_hash_trace.cpp + tools/hash-trace-diff.sh; step 0 passed at -O1: Win MinGW = Linux GCC; not covered: -O3/MSVC, ARM, focus, multiples of 40) with a moving player, LOD/FAR on: shared foci must keep traces identical.
- New scenario net/water-lockstep (modelled on net/late-join-lag and net/join-late-spawn): two loopback machines, same seed; pour + dig one side; StateHash equal after N ticks; late joiner resyncs and converges. The MP handshake must agree sim-affecting switches (kb water.contract-fluid-sim-switches).

## Implementation steps (one delegate each)

1. Water snapshot API: in-memory brick blocks (fill, flags, target, shut, counters), no FILE*. Files: src/engine/fluid.cpp, src/engine/fluid.h. Test: round-trip TEST (hash equal after load).
2. Stamped clock: step-to-tick API (catch-up, wait, anchor). Files: src/engine/fluid.cpp, src/engine/fluid.h. Test: unit TEST (3 behind = 3 ticks same substeps; early waits).
3. Water-action events: tick-stamped queue (edits, Take/Pour, sources/sinks, factory). Files: src/engine/fluid.cpp, src/engine/fluid.h, src/space/hostserver.cpp. Test: unit TEST ((tick, seq) order).
4. Messages: FluidStamp, FluidMismatch, FluidResyncWant, FluidState (kNetProtocol bump; reserve in tools/ci/protocol_reservations.txt). Files: src/engine/netproto.h, src/engine/net.cpp, src/space/hostserver.cpp. Test: netproto round-trip/fuzz.
5. Hash exchange: 40-tick comparison + host comparer. Files: src/space/hostserver.cpp, src/engine/fluid.cpp. Test: scenario net/water-lockstep (injected divergence reported).
6. Resync: blocks, 3/min limit, pause/apply/anchor/resume. Files: src/space/hostserver.cpp, src/engine/fluid.cpp. Test: scenario (resync converges; 4th refused).
7. Hash-trace: moving player, LOD/FAR on. Files: tests/scenarios/water_hash_trace.cpp. Test: identical traces (tools/hash-trace-diff.sh).

## Open questions

- The wire has sim ticks (60 Hz: MsgWelcome/MsgPong.serverTick, netproto.h:169) but no fluid tick (40 Hz grid); dropped steps diverge the sim clocks: the stamp is a new field/message, not a redesign.
- Bandwidth: full-body resync vs a changed-region list; the section ring (#3652) tracks changed sections locally and could bound it.
- Stamp rate: a client steps only up to the last stamp, and stamps come ~1/s, so between stamps it either stalls or runs on its own clock. Pick one before step 2; it sets how far ahead of a stamp a client may run.
- Sim clock: `gSimTick` drops steps under load (`kSimMaxSteps` = 6, `gSimDropped`, simclock.h:14-25, #2734), so two machines can reach the same stamp at different sim times. Net sessions need no drops or a deterministic re-anchor. This is ours to design (Planner ruling 2026-12-12) and is not in steps 1-7.
- CrustLava timing reads the wall clock (`GetTime()`, per the 2026-12-12 plan note on Z:); it must run on fluid ticks in net sessions before StateHash can agree. Not in steps 1-7.
- Input delay: the Planner's D3 (4 ticks, input barrier on the server) is not in this design; the stamp here is a clock, not a barrier. Decide whether actions need the barrier before step 3.
- Focus feed: the every-player positions behind the D6 shared foci are not designed here (see the D6 ruling above).

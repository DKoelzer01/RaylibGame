---
id: progression.gotcha-machine-state-broadcast
title: Machine states go out at 2 Hz and only when changed: the host's two gates in src/space/hostserver.cpp
kind: gotcha
area: progression
topics: [network, machines, broadcast, dedup]
sources: [src/space/hostserver.cpp:StatesOut, src/engine/netproto.h:MsgMachineStates, src/engine/simclock.h:kSimHz, "#3913", "#332", "#3914", "#1243", src/engine/factory.cpp:StalledParts]
paths: [src/space/hostserver.cpp, src/engine/netproto.h, src/engine/simclock.h, src/space/netclient.cpp, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 b992aa01 p2-3893-batch3
status: draft
---
**Symptom.** A client sees a plot's working parts or anvil workpieces only when they change; a spec expecting a
MsgMachineStates every tick is wrong.

**Cause.** The host loop in src/space/hostserver.cpp is gated twice. A cadence gate runs it at most every 30 sim
ticks — 2 Hz, kSimHz = 60 (src/engine/simclock.h). Then, per joined peer, per plot within kMachineRange (150 m) of
the player's nearest body, `StatesOut(sent, parts, last, now)` suppresses the message unless the sorted
`Factory::WorkingParts` list or the `Factory::AnvilWorkpieces` list (#3913) differs from what that session last got
for that (body, plot) — machineStatesSent / machineAnvilsSent. MsgMachineStates (src/engine/netproto.h) carries the
whole lists every time; the client replaces its plot's lists with them. The same two gates carry the stalled and unpowered part lists (#3914): `ListOut` dedups `Factory::StalledParts` / `Factory::UnpoweredParts` per (body, plot) through machineStalledSent / machineUnpoweredSent. The stall REASONS (no power, output full, no fuel, no water - `stalledByPlot`, #1243) never cross: the wire carries the two part lists, not the reasons; the client passes them to `Factory::SetRemoteStalled` (src/space/netclient.cpp). The dedup helpers are directly testable from `TEST(HostServer,...)` in the same file: `MachineStatesGoOutWhenTheAnvilsChange`, `MachineStatesGoOutWhenTheStalledChange`.

**How the two lists are classified (host, src/engine/factory.cpp).** A machine whose power net is missing gets `MachineStatus::NoPower` (`if (m.powerNet < 0)` in the machine step). The publish loop counts a part stalled when its status is neither Idle nor NoLoad, and unpowered when the status is NoPower - so unpowered is a subset of stalled, and a lone machine with no power infrastructure is a deterministic "stalled" premise for net tests. `Factory::StalledParts` / `Factory::UnpoweredParts` serve those per-(body, plot) lists (stalledByPlot / unpoweredByPlot, republished when changed); a client receives them through the same ListOut gate and applies them with `Factory::SetRemoteStalled` (the unit test AJoinedClientHearsTheHostsStalledAndUnpoweredParts in factory.cpp pins the whole-lists-replace-per-plot rule).

**What to do.** Cite src/space/hostserver.cpp for the loop and both gates, never src/engine. The cadence counts sim
ticks: a paused or slowed sim sends less often.

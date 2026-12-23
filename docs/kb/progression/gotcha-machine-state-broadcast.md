---
id: progression.gotcha-machine-state-broadcast
title: "Machine states go out at 2 Hz and only when changed: the host's two gates in src/space/hostserver.cpp"
kind: gotcha
area: progression
topics: [network, machines, broadcast, dedup]
sources: [src/space/hostserver.cpp:StatesOut, src/engine/netproto.h:MsgMachineStates, src/engine/simclock.h:kSimHz, "#3913", "#332", "#3914", "#1243", src/engine/factory.cpp:StalledParts]
paths: [src/space/hostserver.cpp, src/engine/netproto.h, src/engine/simclock.h, src/space/netclient.cpp, src/engine/factory.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kbp1-g4
status: draft
---
**Symptom.** A client sees a plot's working parts or anvil workpieces only when they change; a spec expecting a
MsgMachineStates every tick is wrong.

**Cause.** The host loop in src/space/hostserver.cpp is gated twice. A cadence gate runs it at most every 30 sim
ticks — 2 Hz, kSimHz = 60 (src/engine/simclock.h). Then, per joined peer, for each plot of the player's nearest body whose origin is within kMachineRange (150 m) of the player, the message is
skipped unless something differs from what that session last got for that (body, plot): the sorted
`Factory::WorkingParts` list or the `Factory::AnvilWorkpieces` list (#3913) (`StatesOut`; machineStatesSent /
machineAnvilsSent), the stalled or unpowered list (`ListOut`), or the work rates (`RatesOut`, #4211). MsgMachineStates (src/engine/netproto.h) carries the
whole lists every time; the client replaces its plot's lists with them. The same two gates carry the stalled and unpowered part lists (#3914): `ListOut` dedups `Factory::StalledParts` / `Factory::UnpoweredParts` per (body, plot) through machineStalledSent / machineUnpoweredSent. MsgMachineStates does not carry each part's stall reason (no power, output full, no fuel, no water; `stalledByPlot`, #1243), only the two part lists; the client passes them to `Factory::SetRemoteStalled` (src/space/netclient.cpp). The dedup helpers are directly testable from `TEST(HostServer,...)` in the same file: `MachineStatesGoOutWhenTheAnvilsChange`, `MachineStatesGoOutWhenTheStalledChange`.

**How the two lists are classified (host, src/engine/factory.cpp).** An EU machine with a recipe to run and no power net gets `MachineStatus::NoPower` (`if (m.powerNet < 0)` in the machine step). The publish loop counts a part stalled when its status is none of Working, Idle or NoLoad, and unpowered when the status is NoPower - so unpowered is a subset of stalled, and a lone EU machine holding a recipe's inputs with no power infrastructure is a "stalled" premise for net tests. `Factory::StalledParts` / `Factory::UnpoweredParts` serve those per-(body, plot) lists (stalledByPlot / unpoweredByPlot, republished when changed); a client receives them through the same ListOut gate and applies them with `Factory::SetRemoteStalled` (the unit test AJoinedClientHearsTheHostsStalledAndUnpoweredParts in factory.cpp pins the whole-lists-replace-per-plot rule).

**What to do.** Cite src/space/hostserver.cpp for the loop and both gates, never src/engine. The cadence counts sim
ticks: a paused or slowed sim sends less often.

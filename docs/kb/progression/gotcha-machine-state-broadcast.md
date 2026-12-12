---
id: progression.gotcha-machine-state-broadcast
title: Machine states go out at 2 Hz and only when changed: the host's two gates in src/space/hostserver.cpp
kind: gotcha
area: progression
topics: [network, machines, broadcast, dedup]
sources: [src/space/hostserver.cpp:StatesOut, src/engine/netproto.h:MsgMachineStates, src/engine/simclock.h:kSimHz, "#3913", "#332"]
paths: [src/space/hostserver.cpp, src/engine/netproto.h, src/engine/simclock.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2514bd7c delegate-p2-3893
status: draft
---
**Symptom.** A client sees a plot's working parts or anvil workpieces only when they change; a spec expecting a
MsgMachineStates every tick is wrong.

**Cause.** The host loop in src/space/hostserver.cpp is gated twice. A cadence gate runs it at most every 30 sim
ticks — 2 Hz, kSimHz = 60 (src/engine/simclock.h). Then, per joined peer, per plot within kMachineRange (150 m) of
the player's nearest body, `StatesOut(sent, parts, last, now)` suppresses the message unless the sorted
`Factory::WorkingParts` list or the `Factory::AnvilWorkpieces` list (#3913) differs from what that session last got
for that (body, plot) — machineStatesSent / machineAnvilsSent. MsgMachineStates (src/engine/netproto.h) carries the
whole lists every time; the client replaces its plot's lists with them.

**What to do.** Cite src/space/hostserver.cpp for the loop and both gates, never src/engine. The cadence counts sim
ticks: a paused or slowed sim sends less often.

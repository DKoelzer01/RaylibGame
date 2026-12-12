---
id: progression.gotcha-machine-state-broadcast
title: MsgMachineStates is deduped by the parts vector: a new payload field is suppressed until a part moves
kind: gotcha
area: progression
topics: [multiplayer, machine-states, host]
sources: [src/engine/hostserver.cpp:machineStatesSent, "#594"]
paths: [src/engine/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: draft
---
**Trap:** the host publishes `MsgMachineStates` every 30 ticks (2 Hz) per (session, (body, plot)) in `src/engine/hostserver.cpp`, deduplicated through the file-scope map `machineStatesSent`, which holds the parts vector last sent for each key: `if (parts == sent) continue; sent = parts;`. A change that only touches a new payload field is suppressed until a part moves, because the comparison sees only the parts vector. Give each new payload field its own last-sent map (or compare the whole struct), and make the helper that publishes update the dedup state on the changed path too.

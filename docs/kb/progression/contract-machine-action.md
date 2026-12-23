---
id: progression.contract-machine-action
title: "MachineAction: how a joined client's machine gesture runs on the host, and how to add one"
kind: contract
area: progression
areas: [progression, ui-ux]
topics: [multiplayer, protocol, machines, teams]
sources: [src/space/machineact.h, src/engine/netproto.h:kNetMachineActionMax, src/engine/netproto.cpp:NetRead, src/space/netguard.cpp:LimitOf, src/space/hostserver.cpp:OnMachineAction, src/space/buildtool.cpp:MachineInteract]
paths: [src/space/machineact.h, src/space/machineact.cpp, src/space/hostserver.cpp, src/engine/netproto.h, src/space/netguard.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: draft
---
**Path.** Joined (`MachineAct_Remote()`), UI code calls `gMachineRequest` (src/space/machineact.h), which sends
`MsgMachineAction` (body, plot, part, action, item, count, slot, which, data). Single player acts directly and never sends it.

- `NetRead` (netproto.cpp) refuses an action below 1 or above `kNetMachineActionMax` (netproto.h). machineact.h
  `static_assert`s the codes against it.
- `LimitOf` (netguard.cpp) limits the whole `MachineAction` message per session, so a new code needs no netguard change.
- Host: `OnMachineAction` (hostserver.cpp) ignores a dead or unknown session, answers refusals with a `MsgChat` line, checks
  plot and part, claim and `kMachineReach`, acts on the requester's own `inventory` and sends the changed items back.
  Dungeon actions (vault, lever, hatch) and ruin caches branch off before the `IsMachine` check. An unhandled code returns
  from the switch with no reply.

**Adding an action:** a new `kMachineAct*` code, widen `kNetMachineActionMax`, a host case, and a protocol reservation
(progression.contract-multiplayer).

**Team-scoped work for a joined player** (quests, research, milestones) must select the requester's team around the call,
or it reads the host's own state:
`team = TeamOfSession(session); QuestBook_Select(&TeamQuests_Book(team)); ResearchGate_SelectTeam(team); ...;
QuestBook_Select(nullptr); ResearchGate_SelectTeam(0);`
Examples in hostserver.cpp: `CraftUnlockedFor` and the `kMachineActHandIn` case.

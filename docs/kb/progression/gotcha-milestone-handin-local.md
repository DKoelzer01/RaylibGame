---
id: progression.gotcha-milestone-handin-local
title: Milestone hand-in at a lab runs locally on joined clients: no host request, and a later host team-store push replaces the client's research state
kind: gotcha
area: progression
topics: [milestones, research, multiplayer]
sources: ["src/space/buildtool.cpp:MachineInteract", "src/space/researchgate.cpp:ResearchGate_HandIn", "src/space/researchgate.cpp:Mark", "src/space/netclient.cpp", "src/space/teamstore.cpp:TeamStore_ApplyFromHost", "src/space/hostserver.cpp:SendQuestBook", "#3770", "#3907", "decisions.md 2026-12-12"]
paths: [src/space/buildtool.cpp, src/space/researchgate.cpp, src/space/research.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 a21b7d48 kb-progression-contract-cards-3893j
status: draft
---
**Symptom.** Joined, the lab key on a lab with a deliverable latches the milestone on the client, and the host is never told. The host sends the team store (research section included) only on join, a team change and a quest-book send (`SendQuestBook`); the client applies it over its own `ResearchState` (`TeamStore_ApplyFromHost`), so the local latch can vanish at the next such push (inferred from the code, not run). Whether the items the client removed come back from the host's inventory sync is unverified.

**Cause.** `MachineInteract`'s lab Insert branch (src/space/buildtool.cpp) calls `ResearchGate_HandIn()` with no net-role check, unlike its neighbours (vault, lever, hatch, generic insert), which go through `MachineAct_Remote()` / `gMachineRequest`. `ResearchGate_HandIn` (src/space/researchgate.cpp) mutates `TeamMut()`'s `ResearchState`, removes items from the local inventory and `Mark`s the line. hostserver.cpp has no hand-in `kMachineAct*` case (the codes in src/space/machineact.h stop at the phial), so nothing reaches the host; netclient.cpp's `NetMsg::TeamStore` case calls `TeamStore_ApplyFromHost` on a client. Ruling #3907 (decisions.md 2026-12-12): multiplayer is as seamless as single player; host authority stays with the host.

**What to do.** Fix as a MachineAction request like the lever/vault precedent: a new `kMachineAct*` code in src/space/machineact.h, a `gMachineRequest` branch in `MachineInteract`, and a host case in src/space/hostserver.cpp - the MachineAction message already carries the code, so no new message type. See progression.contract-multiplayer.

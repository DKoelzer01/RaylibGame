---
id: progression.gotcha-milestone-handin-local
title: Milestone hand-in runs locally on joined clients: no host authority, and the host's next team push overwrites the latch
kind: gotcha
area: progression
topics: [milestones, research, multiplayer]
sources: ["src/space/buildtool.cpp:MachineInteract", "src/space/researchgate.cpp:ResearchGate_HandIn", "src/space/researchgate.cpp:Mark", "src/space/netclient.cpp", "#3770", "#3907", "decisions.md 2026-12-12"]
paths: [src/space/buildtool.cpp, src/space/researchgate.cpp, src/space/research.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-14 kb-progression-contract-cards-3893j
status: draft
---
**Symptom.** Joined, the lab key on a lab with a deliverable latches the milestone on the client, then the host's next `team_research` push overwrites the client's `ResearchState` and the latch is gone - or the client spent items the host never saw.

**Cause.** `MachineInteract`'s lab Insert branch (src/space/buildtool.cpp) calls `ResearchGate_HandIn()` with no net-role check, unlike its neighbours (vault, lever, hatch, generic insert), which go through `MachineAct_Remote()` / `gMachineRequest`. `ResearchGate_HandIn` (src/space/researchgate.cpp) mutates `TeamMut()`'s `ResearchState`, removes items from the local inventory and `Mark`s the line. hostserver.cpp has no hand-in MachineAction case, so the host never learns of it; netclient.cpp applies the host's team store over the client's. Ruling #3907 (decisions.md 2026-12-12): multiplayer is as seamless as single player; host authority stays with the host.

**What to do.** Fix as a MachineAction request like the lever/vault precedent: a new `kMachineAct*` code in src/space/machineact.h, a `gMachineRequest` branch in `MachineInteract`, and a host case in src/space/hostserver.cpp - the MachineAction message already carries the code, so no new message type. See progression.contract-multiplayer.

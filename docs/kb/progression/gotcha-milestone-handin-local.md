---
id: progression.gotcha-milestone-handin-local
title: A joined client's milestone hand-in must go to the host, never run ResearchGate_HandIn locally
kind: gotcha
area: progression
topics: [milestones, research, multiplayer]
sources: ["src/space/buildtool.cpp:MachineInteract", "src/space/researchgate.cpp:ResearchGate_HandIn", "src/space/hostserver.cpp:OnMachineAction", "src/space/machineact.h:kMachineActHandIn", "#3770", "#3907", "decisions.md 2026-12-12"]
paths: [src/space/buildtool.cpp, src/space/researchgate.cpp, src/space/hostserver.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b kbp1-g4
status: draft
---
**Trap.** `ResearchGate_HandIn()` changes the local team's research and the local inventory. A joined client that runs it
has its latch overwritten by the host's next team-store push, and the host never hears of it (the old #3770 bug).

**Now.** `MachineInteract`'s lab Insert branch sends `kMachineActHandIn` when `MachineAct_Remote()`; the host runs
`ResearchGate_HandIn(inv, &lines)` on the requester's inventory under the requester's team and answers with one chat line
per completed milestone line. If nothing completed, everything the lab accepts (tools excepted) goes into it. A new
team-progression gesture follows the same route: progression.contract-machine-action.
